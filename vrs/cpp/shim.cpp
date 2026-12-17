// shim.cpp: the C interface of shim.h on top of Meta's VRS library. Images are decoded by vrs::utils::PixelFrame
// (for JPEG: PixelFrame::readJpegFrame, libjpeg-turbo with libjpeg's defaults: integer IDCT, fancy upsampling),
// metadata are read from the records' DataLayout by field name.
#include "shim.h"

#include <cmath>
#include <cstring>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <vrs/DataLayout.h>
#include <vrs/DataPieces.h>
#include <vrs/ErrorCode.h>
#include <vrs/ProgressLogger.h>
#include <vrs/RecordFileReader.h>
#include <vrs/RecordFormatStreamPlayer.h>
#include <vrs/Recordable.h>
#include <vrs/TelemetryLogger.h>

#include <mutex>
#include <vrs/utils/PixelFrame.h>

using namespace vrs;

namespace {

template <class T>
bool getv(DataLayout& dl, const char* name, double& out) {
  auto* p = dl.findDataPieceValue<T>(name);
  if (p != nullptr && p->isAvailable()) {
    out = static_cast<double>(p->get());
    return true;
  }
  return false;
}
bool getNum(DataLayout& dl, const char* name, double& out) {
  return getv<double>(dl, name, out) || getv<float>(dl, name, out) || getv<int64_t>(dl, name, out) ||
      getv<uint64_t>(dl, name, out) || getv<int32_t>(dl, name, out) || getv<uint32_t>(dl, name, out) ||
      getv<int16_t>(dl, name, out) || getv<uint16_t>(dl, name, out) || getv<int8_t>(dl, name, out) ||
      getv<uint8_t>(dl, name, out);
}
template <class T>
bool geti(DataLayout& dl, const char* name, int64_t& out) {
  auto* p = dl.findDataPieceValue<T>(name);
  if (p != nullptr && p->isAvailable()) {
    out = static_cast<int64_t>(p->get());
    return true;
  }
  return false;
}
bool getInt(DataLayout& dl, const char* name, int64_t& out) {
  return geti<int64_t>(dl, name, out) || geti<uint64_t>(dl, name, out) || geti<int32_t>(dl, name, out) ||
      geti<uint32_t>(dl, name, out);
}
bool getBool(DataLayout& dl, const char* name, int32_t& out) {
  auto* p = dl.findDataPieceValue<Bool>(name);
  if (p != nullptr && p->isAvailable()) {
    out = p->get() ? 1 : 0;
    return true;
  }
  int64_t v;
  if (geti<uint8_t>(dl, name, v) || geti<int8_t>(dl, name, v) || getInt(dl, name, v)) {
    out = v != 0;
    return true;
  }
  return false;
}
template <class T>
bool getArr3(DataLayout& dl, const char* name, float* out) {
  auto* p = dl.findDataPieceArray<T>(name, 3);
  if (p != nullptr && p->isAvailable()) {
    T v[3];
    if (p->get(v, 3)) {
      for (int k = 0; k < 3; k++) {
        out[k] = static_cast<float>(v[k]);
      }
      return true;
    }
  }
  return false;
}

// the pixels of a decoded frame, rows packed (no stride padding)
void packPixels(const utils::PixelFrame& frame, std::vector<uint8_t>& pix, uint32_t& w, uint32_t& h, uint32_t& channels,
                uint32_t& format) {
  w = frame.getWidth();
  h = frame.getHeight();
  format = static_cast<uint32_t>(frame.getPixelFormat());
  channels = frame.getPixelFormat() == PixelFormat::GREY8 ? 1 : frame.getPixelFormat() == PixelFormat::RGB8 ? 3 : 0;
  size_t row = static_cast<size_t>(w) * frame.getSpec().getBytesPerPixel();
  size_t stride = frame.getStride();
  pix.resize(row * h);
  const uint8_t* src = frame.rdata();
  for (uint32_t y = 0; y < h; y++) {
    std::memcpy(pix.data() + y * row, src + y * stride, row);
  }
}

enum Mode { kNone, kImage, kImu, kBaro, kLayout };

struct Player : public RecordFormatStreamPlayer {
  Mode mode = kNone;
  bool decode = true;
  bool metaOnly = false;
  bool configLayout = false;
  SvImageMeta* im = nullptr;
  SvImu* imu = nullptr;
  SvBaro* baro = nullptr;
  std::string text;
  utils::PixelFrame frame;
  std::vector<uint8_t> enc, pix;
  bool gotImage = false, imageOk = false;

  bool onDataLayoutRead(const CurrentRecord& rec, size_t blockIndex, DataLayout& dl) override {
    if (mode == kLayout && ((rec.recordType == Record::Type::CONFIGURATION) == configLayout)) {
      std::ostringstream s;
      dl.printLayout(s);
      text += s.str();
    } else if (mode == kImage && rec.recordType == Record::Type::DATA && im != nullptr) {
      getInt(dl, "capture_timestamp_ns", im->capture_ns);
      getNum(dl, "exposure_duration_s", im->exposure_s);
      getNum(dl, "gain", im->gain);
      getNum(dl, "temperature_deg_c", im->temperature);
      getInt(dl, "frame_number", im->frame_number);
    } else if (mode == kImu && rec.recordType == Record::Type::DATA && imu != nullptr) {
      getInt(dl, "capture_timestamp_ns", imu->capture_ns);
      getArr3<float>(dl, "accelerometer", imu->accel) || getArr3<double>(dl, "accelerometer", imu->accel);
      getArr3<float>(dl, "gyroscope", imu->gyro) || getArr3<double>(dl, "gyroscope", imu->gyro);
      getNum(dl, "temperature_deg_c", imu->temperature);
      getBool(dl, "accelerometer_valid", imu->accel_valid);
      getBool(dl, "gyroscope_valid", imu->gyro_valid);
    } else if (mode == kBaro && rec.recordType == Record::Type::DATA && baro != nullptr) {
      getInt(dl, "capture_timestamp_ns", baro->capture_ns);
      getNum(dl, "pressure", baro->pressure);
      getNum(dl, "temperature", baro->temperature);
    }
    return RecordFormatStreamPlayer::onDataLayoutRead(rec, blockIndex, dl);
  }

  bool onImageRead(const CurrentRecord& rec, size_t /*blockIndex*/, const ContentBlock& cb) override {
    if (mode != kImage || gotImage) {
      return true;  // (the image is not read: the reader skips it)
    }
    gotImage = true;
    if (metaOnly) {
      imageOk = true;  // (the image block is skipped, not read)
      return true;
    }
    const ImageContentBlockSpec& spec = cb.image();
    im->image_format = static_cast<uint32_t>(spec.getImageFormat());
    size_t sz = cb.getBlockSize();
    im->encoded_bytes = sz == ContentBlock::kSizeUnknown ? 0 : static_cast<uint32_t>(sz);
    enc.clear();
    if (spec.getImageFormat() == ImageFormat::JPG && sz != ContentBlock::kSizeUnknown) {
      // the path of PixelFrame::readFrame for JPEG (readJpegFrame(reader, size): read the block, decode it),
      // keeping the encoded bytes
      enc.resize(sz);
      if (rec.reader->read(enc.data(), sz) != 0) {
        return false;
      }
      if (!decode) {
        imageOk = true;
        return true;
      }
      imageOk = frame.readJpegFrame(enc);
    } else {
      if (!decode) {
        imageOk = true;
        return true;
      }
      imageOk = frame.readFrame(rec.reader, cb);
    }
    if (!imageOk) {
      return false;
    }
    packPixels(frame, pix, im->width, im->height, im->channels, im->format);
    return true;
  }
};

struct Stream {
  StreamId id;
  std::vector<const IndexRecord::RecordInfo*> data;
  uint32_t nConfig = 0;
};

// VRS's default telemetry logger prints an INFO line for every file opened (one per reader of the pool): this one
// passes errors and warnings on and drops the information events.
struct QuietTelemetry : public TelemetryLogger {
  void logEvent(LogEvent&& event) override {
    if (event.type != TelemetryLogger::kInfoType) {
      TelemetryLogger::logEvent(std::move(event));
    }
  }
};

void setErr(char* err, size_t errlen, const std::string& s) {
  if (err != nullptr && errlen > 0) {
    size_t n = std::min(errlen - 1, s.size());
    std::memcpy(err, s.data(), n);
    err[n] = 0;
  }
}

int64_t copyOut(const std::string& s, char* out, size_t len) {
  if (out != nullptr) {
    std::memcpy(out, s.data(), std::min(len, s.size()));
  }
  return static_cast<int64_t>(s.size());
}

} // namespace

struct SvReader {
  RecordFileReader reader;
  Player player;
  SilentLogger silent;
  std::vector<Stream> streams;
  std::map<StreamId, size_t> byId;

  const Stream* find(uint16_t type, uint16_t inst) const {
    auto it = byId.find(StreamId(static_cast<RecordableTypeId>(type), inst));
    return it == byId.end() ? nullptr : &streams[it->second];
  }
};

extern "C" {

SvReader* sv_open(const char* path, char* err, size_t errlen) {
  static std::once_flag quiet;
  std::call_once(quiet, [] { TelemetryLogger::setLogger(std::make_unique<QuietTelemetry>()); });
  auto r = std::make_unique<SvReader>();
  r->reader.setOpenProgressLogger(&r->silent);
  int st = r->reader.openFile(std::string(path));
  if (st != 0) {
    setErr(err, errlen, std::string("cannot open ") + path + ": " + errorCodeToMessage(st));
    return nullptr;
  }
  for (StreamId id : r->reader.getStreams()) {
    Stream s;
    s.id = id;
    for (const auto* ri : r->reader.getIndex(id)) {
      if (ri->recordType == Record::Type::DATA) {
        s.data.push_back(ri);
      } else if (ri->recordType == Record::Type::CONFIGURATION) {
        s.nConfig++;
      }
    }
    r->byId[id] = r->streams.size();
    r->streams.push_back(std::move(s));
    r->reader.setStreamPlayer(id, &r->player);
  }
  // the configuration records (image sizes and pixel formats of RAW images are declared there)
  r->player.mode = kNone;
  for (const auto& s : r->streams) {
    if (s.nConfig > 0) {
      r->reader.readFirstConfigurationRecord(s.id, &r->player);
    }
  }
  return r.release();
}

void sv_close(SvReader* r) {
  delete r;
}

int sv_stream_count(const SvReader* r) {
  return static_cast<int>(r->streams.size());
}

size_t sv_stream_info(const SvReader* r, int i, uint16_t* type_id, uint16_t* instance, uint32_t* n_data,
                      uint32_t* n_config, char* name, size_t namelen) {
  const Stream& s = r->streams.at(static_cast<size_t>(i));
  *type_id = static_cast<uint16_t>(s.id.getTypeId());
  *instance = s.id.getInstanceId();
  *n_data = static_cast<uint32_t>(s.data.size());
  *n_config = s.nConfig;
  return static_cast<size_t>(copyOut(s.id.getTypeName(), name, namelen));
}

int64_t sv_data_times(const SvReader* r, uint16_t type_id, uint16_t instance, double* out, size_t n) {
  const Stream* s = r->find(type_id, instance);
  if (s == nullptr) {
    return -1;
  }
  size_t m = std::min(n, s->data.size());
  for (size_t i = 0; i < m; i++) {
    out[i] = s->data[i]->timestamp;
  }
  return static_cast<int64_t>(m);
}

int64_t sv_file_tag(const SvReader* r, const char* name, char* out, size_t len) {
  const auto& tags = r->reader.getTags();
  auto it = tags.find(name);
  if (it == tags.end()) {
    return -1;
  }
  return copyOut(it->second, out, len);
}

int64_t sv_stream_tag(const SvReader* r, uint16_t type_id, uint16_t instance, const char* name, char* out, size_t len) {
  const Stream* s = r->find(type_id, instance);
  if (s == nullptr) {
    return -1;
  }
  const StreamTags& t = r->reader.getTags(s->id);
  auto it = t.user.find(name);
  if (it != t.user.end()) {
    return copyOut(it->second, out, len);
  }
  it = t.vrs.find(name);
  if (it != t.vrs.end()) {
    return copyOut(it->second, out, len);
  }
  return -1;
}

int sv_read_image(SvReader* r, uint16_t type_id, uint16_t instance, uint32_t index, SvImageMeta* meta, int decode) {
  const Stream* s = r->find(type_id, instance);
  if (s == nullptr) {
    return -1;
  }
  if (index >= s->data.size()) {
    return -2;
  }
  const IndexRecord::RecordInfo* ri = s->data[index];
  *meta = SvImageMeta{};
  meta->record_time = ri->timestamp;
  meta->capture_ns = -1;
  meta->exposure_s = meta->gain = meta->temperature = std::nan("");
  meta->frame_number = -1;
  Player& p = r->player;
  p.mode = kImage;
  p.decode = decode == 1;
  p.metaOnly = decode == 2;
  p.im = meta;
  p.gotImage = p.imageOk = false;
  p.pix.clear();
  int st = r->reader.readRecord(*ri);
  p.mode = kNone;
  p.im = nullptr;
  if (st != 0) {
    return -3;
  }
  if (!p.gotImage) {
    return -4;
  }
  return p.imageOk ? 0 : -5;
}

const uint8_t* sv_pixels(const SvReader* r, size_t* size) {
  *size = r->player.pix.size();
  return r->player.pix.data();
}

const uint8_t* sv_encoded(const SvReader* r, size_t* size) {
  *size = r->player.enc.size();
  return r->player.enc.data();
}

struct SvDecoder {
  utils::PixelFrame frame;
  std::vector<uint8_t> buf, pix;
};

SvDecoder* sv_decoder_new(void) {
  return new SvDecoder();
}

void sv_decoder_free(SvDecoder* d) {
  delete d;
}

int sv_decode_jpeg(SvDecoder* d, const uint8_t* buf, size_t n, uint32_t* w, uint32_t* h, uint32_t* channels, uint32_t* format) {
  d->buf.assign(buf, buf + n);
  if (!d->frame.readJpegFrame(d->buf)) {
    return -5;
  }
  packPixels(d->frame, d->pix, *w, *h, *channels, *format);
  return 0;
}

const uint8_t* sv_decoder_pixels(const SvDecoder* d, size_t* size) {
  *size = d->pix.size();
  return d->pix.data();
}

int64_t sv_read_imu(SvReader* r, uint16_t type_id, uint16_t instance, uint32_t start, uint32_t n, SvImu* out) {
  const Stream* s = r->find(type_id, instance);
  if (s == nullptr) {
    return -1;
  }
  Player& p = r->player;
  int64_t k = 0;
  for (uint32_t i = start; i < s->data.size() && i < start + static_cast<uint64_t>(n); i++, k++) {
    SvImu* u = out + k;
    *u = SvImu{};
    u->record_time = s->data[i]->timestamp;
    u->capture_ns = -1;
    u->temperature = std::nan("");
    for (int c = 0; c < 3; c++) {
      u->accel[c] = u->gyro[c] = std::nanf("");
    }
    p.mode = kImu;
    p.imu = u;
    int st = r->reader.readRecord(*s->data[i]);
    p.mode = kNone;
    p.imu = nullptr;
    if (st != 0) {
      return -3;
    }
  }
  return k;
}

int64_t sv_read_baro(SvReader* r, uint16_t type_id, uint16_t instance, uint32_t start, uint32_t n, SvBaro* out) {
  const Stream* s = r->find(type_id, instance);
  if (s == nullptr) {
    return -1;
  }
  Player& p = r->player;
  int64_t k = 0;
  for (uint32_t i = start; i < s->data.size() && i < start + static_cast<uint64_t>(n); i++, k++) {
    SvBaro* b = out + k;
    *b = SvBaro{};
    b->record_time = s->data[i]->timestamp;
    b->capture_ns = -1;
    b->pressure = b->temperature = std::nan("");
    p.mode = kBaro;
    p.baro = b;
    int st = r->reader.readRecord(*s->data[i]);
    p.mode = kNone;
    p.baro = nullptr;
    if (st != 0) {
      return -3;
    }
  }
  return k;
}

int64_t sv_layout_text(SvReader* r, uint16_t type_id, uint16_t instance, uint32_t index, int config, char* out, size_t len) {
  const Stream* s = r->find(type_id, instance);
  if (s == nullptr) {
    return -1;
  }
  const IndexRecord::RecordInfo* ri = nullptr;
  if (config != 0) {
    ri = r->reader.getRecord(s->id, Record::Type::CONFIGURATION, index);
  } else if (index < s->data.size()) {
    ri = s->data[index];
  }
  if (ri == nullptr) {
    return -2;
  }
  Player& p = r->player;
  p.mode = kLayout;
  p.configLayout = config != 0;
  p.text.clear();
  int st = r->reader.readRecord(*ri);
  p.mode = kNone;
  if (st != 0) {
    return -3;
  }
  return copyOut(p.text, out, len);
}

} // extern "C"
