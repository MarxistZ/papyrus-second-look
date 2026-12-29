"""Optional follow-up: pinned public native CT bricks and upstream header files."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import sys
from urllib.request import urlopen

from surfaces import BUCKET, HERE, SAMPLES

COMMIT = "4d992c060f542cb752879f5185bbf6e938a22e83"
CPP = f"https://raw.githubusercontent.com/ScrollPrize/villa/{COMMIT}/vc_reader/src/cpp/"
HEADERS = {
    "geometry/math.hpp": "bb34f012c1c021ab89e3e7d0736a1155aa50ce744a917a883de1511ff56de480",
    "grid/derivatives.hpp": "107b773334f3ca3c1ec975867b75a5688143510b32a5133dd92f5c0aa8516d98",
    "grid/points.hpp": "9e5afe675d391ff8a896d03911df3e1c72ded755b44e84c0d9738531dfa99a0c",
    "rounding.hpp": "93aa0540b758aff275f9493c7c581e0be8cc5efe0524c20c782966268f5564ba",
    "sampling_math.hpp": "ceb6ba8ad603f81db570544bd81a612160b3e0af546339845e8b0e75fce6d558",
}
# Each list follows the 1/4, 1/2, 3/4 grid-column positions, in that order.
# Native scan chunk coordinates are given in Z,Y,X order.
BRICKS = {
    "PHerc0211": [
        ((66, 30, 31), "b86b9d354dc21c334fc07ccfdd825055ead581deee86380943907bf390ee4f8f"),
        ((66, 31, 24), "4d93a9e1f1c6c2566c0145c1e85638d6736e60f77c12cc21b709036fd6eb4b0e"),
        ((65, 26, 25), "8ec884829603414492c44ee69b199d547d8fab5502db270142d022e9b2ab7de9"),
    ],
    "PHerc0139": [
        ((39, 23, 21), "6e3ea632850bd71fc3ed3a66b9dd9c3e0b7987da5ca86e9a74733025f8d9c9c8"),
        ((38, 26, 31), "5bed6240507f9588b7ccfd2b4f65b71233950362173aec10932cae812e5291d6"),
        ((38, 31, 21), "c3ca51f758fd29f8d7aa88a618d5cf727d1af33e85f15e97d5ebccf77d041678"),
    ],
    "PHerc0172": [
        ((56, 40, 41), "a193919977c94595f364a3d35aedb71fcd4694f0ab4404bfb8c9fd6b5bbeae7e"),
        ((58, 23, 55), "58889d90e255d4a0e8c6030088637be0965723930931a74acb37a25e08424dd7"),
        ((57, 10, 32), "517a70572f6f4c4e30ff76eba3b021a2021f517a7716aa7e27a21c194222c3e6"),
    ],
    "PHercParis4": [
        ((16, 4, 5), "1924c6363840e7cf35abf3fb07f8fd769227e0a38f723e3eaf89aef89c5a12b3"),
        ((17, 7, 13), "6540cb3e4b63ffbc64c24e29bc70e66b93f3b6317280fb718fb232c4d180fa70"),
        ((17, 6, 5), "1446f7e2e24ec2eb31d9a4b32f40ac97a6f280f2e483435d4098d1f35b3d4b6a"),
    ],
}


def brick_file(name, brick):
    return HERE / ".data" / name / ("ct-" + ".".join(map(str, brick)))


def items(headers_only=False):
    for f, digest in HEADERS.items():
        yield HERE / ".data/villa" / f, CPP + f, digest, 100_000
    if headers_only:
        return
    for name, objects in BRICKS.items():
        desc = SAMPLES[name]
        for brick, digest in objects:
            if (brick[0]+1)*128 > desc["shape_zyx"][0]*2//3:
                raise ValueError("Skip high-Z third")
            suffix = "/".join(map(str, brick))
            url = f"{BUCKET}{desc['volume']}/0/{suffix}"
            yield brick_file(name, brick), url, digest, 2_200_000


def verify(item, download=False):
    path, url, digest, limit = item
    new = download and not path.exists()
    if new:
        with urlopen(url, timeout=30) as r:
            data = r.read(limit + 1)
    else:
        data = path.read_bytes()
    if len(data) > limit or sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected bytes: {url}")
    if new:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as stream:
            stream.write(data)
    return len(data)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--fetch"], ["--check-headers"]):
        raise SystemExit("Usage: python inputs_ct.py [--fetch|--check-headers]")
    with ThreadPoolExecutor(3) as pool:
        sizes = list(pool.map(lambda item: verify(item, "--fetch" in sys.argv),
                              items("--check-headers" in sys.argv)))
    print(f"SHA-256 matched for {len(sizes)} inputs, {sum(sizes):,} bytes.")
