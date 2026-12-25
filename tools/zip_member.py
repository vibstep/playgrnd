#!/usr/bin/env python3
"""zip_member.py <url> <member> <out file> [--list] [--size <bytes>] [--conn <n>] : one member of a zip archive on
a web server, without downloading the archive.

The archive's list of members is at its end; it is read with a request for the last bytes, and the member's bytes
are then requested alone, in <n> parallel pieces (default 6; a server that is slow per connection). The member may
be stored as it is or deflated in the archive; its CRC-32 is checked against the archive's list. An interrupted download is taken up where it stopped (<out file>.part<i>).
--list prints the members (size, name) and ends. --size: the archive's size when the server does not tell it.
Only the Python standard library is used. Exit code 0: the member is in <out file>.
"""
import struct
import sys
import threading
import urllib.request
import zlib
import os


def fetch(url, a, b, tries=6):
    """bytes a .. b (inclusive)"""
    for k in range(tries):
        try:
            rq = urllib.request.Request(url, headers={'Range': 'bytes=%d-%d' % (a, b), 'User-Agent': 'zip-member/1'})
            with urllib.request.urlopen(rq, timeout=60) as r:
                if r.status != 206:
                    raise IOError('the server ignores range requests (status %d)' % r.status)
                return r.read()
        except Exception as e:  # noqa: BLE001 (any failure of the request: try again)
            err = e
    raise IOError('%s: bytes %d-%d: %s' % (url, a, b, err))


def total_size(url):
    rq = urllib.request.Request(url, headers={'Range': 'bytes=0-0', 'User-Agent': 'zip-member/1'})
    with urllib.request.urlopen(rq, timeout=60) as r:
        cr = r.headers.get('Content-Range', '')
        return int(cr.split('/')[-1]) if '/' in cr and cr.split('/')[-1].isdigit() else 0


def members(url, size):
    """name -> (method, crc, stored size, real size, offset of the local header)"""
    n = min(size, 1 << 20)
    tail = fetch(url, size - n, size - 1)
    i = tail.rfind(b'PK\x05\x06')
    if i < 0:
        raise IOError('no zip directory at the end of the file')
    count, cd_size, cd_off = struct.unpack_from('<HII', tail, i + 10)
    j = tail.rfind(b'PK\x06\x06')
    if j >= 0:
        count, cd_size, cd_off = struct.unpack_from('<QQQ', tail, j + 32)
    cd = tail[cd_off - (size - n):] if cd_off >= size - n else fetch(url, cd_off, cd_off + cd_size - 1)
    out, o = {}, 0
    while o + 46 <= len(cd) and cd[o:o + 4] == b'PK\x01\x02':
        method, = struct.unpack_from('<H', cd, o + 10)
        crc, csize, usize, nl, el, cl = struct.unpack_from('<IIIHHH', cd, o + 16)
        off, = struct.unpack_from('<I', cd, o + 42)
        name = cd[o + 46:o + 46 + nl].decode('utf8', 'replace')
        extra = cd[o + 46 + nl:o + 46 + nl + el]
        # zip64: the sizes and the offset that do not fit are in the extra field 1, in this order
        e = 0
        while e + 4 <= len(extra):
            tag, ln = struct.unpack_from('<HH', extra, e)
            if tag == 1:
                f = e + 4
                if usize == 0xFFFFFFFF:
                    usize, = struct.unpack_from('<Q', extra, f); f += 8
                if csize == 0xFFFFFFFF:
                    csize, = struct.unpack_from('<Q', extra, f); f += 8
                if off == 0xFFFFFFFF:
                    off, = struct.unpack_from('<Q', extra, f)
            e += 4 + ln
        out[name] = (method, crc, csize, usize, off)
        o += 46 + nl + el + cl
    return out


def main():
    a = sys.argv[1:]
    opt = {'--size': 0, '--conn': 6}
    for k in list(opt):
        if k in a:
            i = a.index(k); opt[k] = int(a[i + 1]); del a[i:i + 2]
    listing = '--list' in a
    if listing:
        a.remove('--list')
    if len(a) < (1 if listing else 3):
        sys.exit(__doc__)
    url = a[0]
    size = opt['--size'] or total_size(url)
    if size <= 0:
        sys.exit('%s: the server does not tell the size (give --size)' % url)
    mem = members(url, size)
    if listing:
        for name, m in mem.items():
            print(m[3], name)
        return
    name, out = a[1], a[2]
    if name not in mem:
        sys.exit('%s: not in the archive (--list shows its members)' % name)
    method, crc, csize, usize, off = mem[name]
    if method not in (0, 8):
        sys.exit('%s: packed in the archive by method %d, which is not read here; download the archive instead' % (name, method))
    head = fetch(url, off, off + 29)
    nl, el = struct.unpack_from('<HH', head, 26)
    start = off + 30 + nl + el
    conn = max(1, min(opt['--conn'], 16))
    piece = (csize + conn - 1) // conn
    fail = []

    def work(i):
        lo, hi = start + i * piece, min(start + (i + 1) * piece, start + csize) - 1
        part = '%s.part%d' % (out, i)
        try:
            for _ in range(200):
                have = os.path.getsize(part) if os.path.exists(part) else 0
                if lo + have > hi:
                    return
                chunk = fetch(url, lo + have, min(hi, lo + have + (8 << 20) - 1))
                with open(part, 'ab') as f:
                    f.write(chunk)
            raise IOError('piece %d: too many requests' % i)
        except Exception as e:  # noqa: BLE001
            fail.append(str(e))

    th = [threading.Thread(target=work, args=(i,)) for i in range(conn)]
    for t in th:
        t.start()
    for t in th:
        t.join()
    if fail:
        sys.exit('%s: %s (run again to go on)' % (name, fail[0]))
    # the pieces in order, unpacked when the archive holds the member deflated; the checksum is that of the result
    c, n = 0, 0
    z = zlib.decompressobj(-15) if method == 8 else None
    with open(out + '.tmp', 'wb') as f:
        for i in range(conn):
            with open('%s.part%d' % (out, i), 'rb') as p:
                while True:
                    b = p.read(1 << 22)
                    if not b:
                        break
                    if z:
                        try:
                            b = z.decompress(b)
                        except zlib.error:
                            c = -1
                            break
                    c = zlib.crc32(b, c); n += len(b); f.write(b)
        if z and c != -1:
            b = z.flush()
            c = zlib.crc32(b, c); n += len(b); f.write(b)
    if n != usize or (c & 0xFFFFFFFF) != crc:
        os.unlink(out + '.tmp')
        for i in range(conn):
            os.unlink('%s.part%d' % (out, i))
        sys.exit('%s: %d of %d bytes, checksum %08x, the archive says %08x: the pieces are deleted, run again' % (name, n, usize, c & 0xFFFFFFFF, crc))
    os.replace(out + '.tmp', out)
    for i in range(conn):
        os.unlink('%s.part%d' % (out, i))
    print('%s: %d bytes, checksum as in the archive' % (name, n))


if __name__ == '__main__':
    main()
