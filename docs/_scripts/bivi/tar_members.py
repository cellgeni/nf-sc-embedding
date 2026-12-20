"""List the members of a remote, uncompressed tar file by reading only its 512-byte headers with HTTP range requests.

Prints one line per member: the offset of its data, its size, its type and its name (tab-separated). Handles GNU
long names (type L) and pax headers (type x, path=).

    python3 -I tar_members.py <url>
"""
import sys
import urllib.request


def fetch(url, start, length):
    request = urllib.request.Request(url, headers={"Range": f"bytes={start}-{start + length - 1}"})
    with urllib.request.urlopen(request, timeout=120) as response:
        return response.read()


def octal(field):
    if field[0] & 0x80:  # GNU base-256, for sizes of 8 GiB and more
        return int.from_bytes(bytes([field[0] & 0x7F]) + field[1:], "big")
    field = field.rstrip(b"\0 ").strip()
    return int(field, 8) if field else 0


def members(url):
    offset = 0
    long_name = None
    while True:
        header = fetch(url, offset, 512)
        if len(header) < 512 or header == b"\0" * 512:
            return
        name = header[0:100].rstrip(b"\0").decode()
        prefix = header[345:500].rstrip(b"\0").decode()
        size = octal(header[124:136])
        kind = header[156:157]
        data = offset + 512
        if kind == b"L":
            long_name = fetch(url, data, size).rstrip(b"\0").decode()
        elif kind == b"x":
            for line in fetch(url, data, size).decode().splitlines():
                if " path=" in line:
                    long_name = line.split(" path=", 1)[1]
        else:
            full = long_name or (f"{prefix}/{name}" if prefix else name)
            long_name = None
            yield data, size, kind.rstrip(b"\0").decode() or "0", full  # an old-format regular file's type is NUL
        offset = data + (size + 511) // 512 * 512


if __name__ == "__main__":
    for data, size, kind, name in members(sys.argv[1]):
        print(f"{data}\t{size}\t{kind}\t{name}", flush=True)
