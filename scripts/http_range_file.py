"""Read-only seekable file-like object backed by HTTP Range requests."""
import urllib.request

class HttpRangeFile:
    def __init__(self, url, chunk=1 << 20, timeout=60):
        self.url = url
        self.chunk = chunk
        self.timeout = timeout
        self.pos = 0
        self.cache = {}
        self._size = None
        h = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(h, timeout=timeout) as r:
            self._size = int(r.headers["Content-Length"])

    @property
    def size(self):
        return self._size

    def readable(self): return True
    def seekable(self): return True
    def writable(self): return False
    def tell(self): return self.pos

    def seek(self, offset, whence=0):
        if whence == 0: self.pos = int(offset)
        elif whence == 1: self.pos += int(offset)
        elif whence == 2: self.pos = self._size + int(offset)
        else: raise ValueError(whence)
        if self.pos < 0: raise OSError("negative seek")
        return self.pos

    def read(self, n=-1):
        if n is None or n < 0:
            n = self._size - self.pos
        if n == 0: return b""
        out = bytearray()
        end = min(self._size, self.pos + n)
        cur = self.pos
        while cur < end:
            ci = cur // self.chunk
            if ci not in self.cache:
                s = ci * self.chunk
                e = min(self._size, s + self.chunk)
                req = urllib.request.Request(self.url, headers={"Range": f"bytes={s}-{e-1}", "User-Agent": "Mozilla/5.0"})
                with urllib.request.urlopen(req, timeout=self.timeout) as r:
                    data = r.read()
                if len(data) != e - s:
                    raise OSError(f"short range read {len(data)} vs {e-s} at {s}")
                self.cache[ci] = data
            blk = self.cache[ci]
            off = cur - ci * self.chunk
            take = min(end - cur, len(blk) - off)
            out.extend(blk[off:off + take])
            cur += take
        self.pos = end
        return bytes(out)
