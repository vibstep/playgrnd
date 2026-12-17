// shim.h: a C interface to Meta's VRS library (RecordFileReader, RecordFormatStreamPlayer, DataLayout, PixelFrame)
// for the Rust crate srif-vrs. One `SvReader` is one open file with its own file handle and buffers: it must be
// used by one thread at a time (the crate keeps a pool of them).
#pragma once
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct SvReader SvReader;

// Open a .vrs file (index read, first configuration record of every stream read). NULL on failure, with a message
// in err (NUL-terminated, at most errlen bytes).
SvReader* sv_open(const char* path, char* err, size_t errlen);
void sv_close(SvReader* r);

// Streams, in StreamId order: type id, instance id, number of data and of configuration records. The VRS name of
// the stream's type (e.g. "Camera Data (SLAM)") is written to name (returned: its full length).
int sv_stream_count(const SvReader* r);
size_t sv_stream_info(const SvReader* r, int i, uint16_t* type_id, uint16_t* instance, uint32_t* n_data,
                      uint32_t* n_config, char* name, size_t namelen);

// Index times (seconds, double, as stored in the file's index) of the data records of a stream, in stream order;
// returns the count written (at most n), -1 if the stream does not exist.
int64_t sv_data_times(const SvReader* r, uint16_t type_id, uint16_t instance, double* out, size_t n);

// A file tag (e.g. "calib_json"); returns its length (copied up to len bytes, not NUL-terminated), -1 if missing.
int64_t sv_file_tag(const SvReader* r, const char* name, char* out, size_t len);
// A stream tag (VRS "user" tags of the stream, then its "vrs" tags); same convention.
int64_t sv_stream_tag(const SvReader* r, uint16_t type_id, uint16_t instance, const char* name, char* out, size_t len);

// The metadata of an image record (the fields of Aria's image DataLayout; NaN / -1 when absent).
typedef struct {
  double record_time;      // index time, s
  int64_t capture_ns;      // capture_timestamp_ns
  double exposure_s;       // exposure_duration_s
  double gain;             // gain
  double temperature;      // temperature_deg_c
  int64_t frame_number;    // frame_number
  uint32_t width, height;  // decoded image
  uint32_t channels;       // 1: GREY8, 3: RGB8 (other pixel formats: 0, see format)
  uint32_t format;         // vrs::PixelFormat of the decoded frame
  uint32_t image_format;   // vrs::ImageFormat of the record (1 RAW, 2 JPG, 3 PNG, ...)
  uint32_t encoded_bytes;  // size of the image block in the file
} SvImageMeta;

// Read data record `index` of an image stream and decode its image with vrs::utils::PixelFrame. The pixels are held
// by the reader until the next call (sv_pixels: pointer and size, rows packed: width * channels bytes per row).
// decode: 1 decode; 0 keep the encoded block only (sv_encoded); 2 metadata only (the image block is not read).
// Returns 0, or an error code (<0).
int sv_read_image(SvReader* r, uint16_t type_id, uint16_t instance, uint32_t index, SvImageMeta* meta, int decode);
const uint8_t* sv_pixels(const SvReader* r, size_t* size);
// The encoded image block of the last sv_read_image (for JPEG: the file's JPEG bytes).
const uint8_t* sv_encoded(const SvReader* r, size_t* size);

// JPEG decoding without a reader (what sv_read_image does with the image block: PixelFrame::readJpegFrame), so that
// the file is read under one reader and the images are decoded in parallel. One decoder per thread.
typedef struct SvDecoder SvDecoder;
SvDecoder* sv_decoder_new(void);
void sv_decoder_free(SvDecoder* d);
// Returns 0 (w, h, channels, vrs::PixelFormat set; pixels with sv_decoder_pixels, rows packed) or <0.
int sv_decode_jpeg(SvDecoder* d, const uint8_t* buf, size_t n, uint32_t* w, uint32_t* h, uint32_t* channels, uint32_t* format);
const uint8_t* sv_decoder_pixels(const SvDecoder* d, size_t* size);

// One sample of an IMU stream (Aria's motion DataLayout).
typedef struct {
  double record_time;
  int64_t capture_ns;
  float accel[3];        // accelerometer, m/s^2 (as recorded: no calibration applied)
  float gyro[3];         // gyroscope, rad/s
  double temperature;    // temperature_deg_c (NaN when not recorded)
  int32_t accel_valid, gyro_valid;
} SvImu;

// Data records [start, start + n) of an IMU stream (read in file order); returns the number read, <0 on error.
int64_t sv_read_imu(SvReader* r, uint16_t type_id, uint16_t instance, uint32_t start, uint32_t n, SvImu* out);

// One sample of a barometer stream (Aria's barometer DataLayout: capture_timestamp_ns, pressure, temperature).
typedef struct {
  double record_time;
  int64_t capture_ns;
  double pressure;     // pressure, Pa (as recorded)
  double temperature;  // temperature, degC (NaN when not recorded)
} SvBaro;

// Data records [start, start + n) of a barometer stream (read in file order, through the index: only the stream's
// own records are read); returns the number read, <0 on error.
int64_t sv_read_baro(SvReader* r, uint16_t type_id, uint16_t instance, uint32_t start, uint32_t n, SvBaro* out);

// The DataLayout of the metadata block of data record `index` as text (DataLayout::printLayout); returns the full
// length, copied up to len bytes. For inspection (srif-vrs info --layout).
int64_t sv_layout_text(SvReader* r, uint16_t type_id, uint16_t instance, uint32_t index, int config, char* out, size_t len);

#ifdef __cplusplus
}
#endif
