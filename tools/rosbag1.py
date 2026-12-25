"""rosbag1.py : a reader of ROS 1 bag files (format 2.0), standard library only. Nothing of the bag is executed.

  connections(path) -> {conn id: {'topic', 'type', 'md5sum', 'message_definition', 'count'}}, from the index
  messages(path, topics=None) -> yields (topic, type, t_record_ns, bytes of the serialized message), in file order
"""
import struct, bz2

def _fields(h):
    d = {}; i = 0
    while i < len(h):
        n, = struct.unpack_from('<I', h, i); i += 4
        kv = h[i:i + n]; i += n
        k, _, v = kv.partition(b'=')
        d[k.decode('ascii', 'replace')] = v
    return d

def _record(f):
    b = f.read(4)
    if len(b) < 4: return None
    hl, = struct.unpack('<I', b)
    if hl > 1 << 20: raise ValueError('record header of %d bytes' % hl)
    h = _fields(f.read(hl))
    dl, = struct.unpack('<I', f.read(4))
    return h, dl

def _open(path):
    f = open(path, 'rb')
    if f.readline().strip() != b'#ROSBAG V2.0': raise ValueError('not a ROS bag of format 2.0')
    h, dl = _record(f)
    if h.get('op') != b'\x03': raise ValueError('no bag header')
    f.seek(dl, 1)
    return f, struct.unpack('<Q', h['index_pos'])[0], struct.unpack('<I', h['conn_count'])[0], struct.unpack('<I', h['chunk_count'])[0]

def connections(path):
    f, ipos, nconn, nchunk = _open(path)
    if ipos == 0: raise ValueError('the bag has no index (not closed)')
    f.seek(ipos); out = {}
    while True:
        r = _record(f)
        if r is None: break
        h, dl = r; data = f.read(dl)
        if h['op'] == b'\x07':
            c, = struct.unpack('<I', h['conn']); d = _fields(data)
            out[c] = {'topic': h['topic'].decode(), 'type': d.get('type', b'').decode(), 'md5sum': d.get('md5sum', b'').decode(),
                      'message_definition': d.get('message_definition', b'').decode('utf-8', 'replace'), 'count': 0}
        elif h['op'] == b'\x06':
            for i in range(0, len(data), 8):
                c, n = struct.unpack_from('<II', data, i)
                if c in out: out[c]['count'] += n
    f.close()
    return out

def messages(path, topics=None):
    f, ipos, nconn, nchunk = _open(path)
    conns = {}
    def walk(buf):
        i = 0
        while i + 4 <= len(buf):
            hl, = struct.unpack_from('<I', buf, i); h = _fields(buf[i + 4:i + 4 + hl]); i += 4 + hl
            dl, = struct.unpack_from('<I', buf, i); i += 4
            op = h.get('op')
            if op == b'\x07':
                c, = struct.unpack('<I', h['conn']); d = _fields(buf[i:i + dl])
                conns[c] = (h['topic'].decode(), d.get('type', b'').decode())
            elif op == b'\x02':
                c, = struct.unpack('<I', h['conn']); s, ns = struct.unpack('<II', h['time'])
                tp = conns.get(c)
                if tp and (topics is None or tp[0] in topics):
                    yield tp[0], tp[1], s * 1000000000 + ns, buf[i:i + dl]
            i += dl
    while True:
        if ipos and f.tell() >= ipos: break
        r = _record(f)
        if r is None: break
        h, dl = r; op = h.get('op')
        if op == b'\x05':
            comp = h['compression']; data = f.read(dl)
            if comp == b'bz2': data = bz2.decompress(data)
            elif comp != b'none': raise ValueError('chunk compression %r is not read' % comp)
            for m in walk(data): yield m
        elif op == b'\x07':
            c, = struct.unpack('<I', h['conn']); d = _fields(f.read(dl))
            conns[c] = (h['topic'].decode(), d.get('type', b'').decode())
        else:
            f.seek(dl, 1)
    f.close()
