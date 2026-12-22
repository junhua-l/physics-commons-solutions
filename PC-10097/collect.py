import collections
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from verify import certify


def collect(path):
    data = json.loads(path.read_text())
    n, seed = map(int, path.stem.split("-"))
    try:
        k = certify(data)
        return n, seed, k, data
    except (ValueError, ArithmeticError) as e:
        print(path, repr(e), flush=True)
        return n, seed, None, None


if __name__ == "__main__":
    counts = collections.defaultdict(dict)
    target = Path(sys.argv[2])
    target.mkdir(exist_ok=False)
    with ProcessPoolExecutor(max_workers=3) as pool:
        paths = sorted(Path(sys.argv[1]).glob("*.json"))
        for i, (n, seed, k, data) in enumerate(pool.map(collect, paths)):
            if k is not None and k not in counts[n]:
                counts[n][k] = seed
                (target / f"{n}-{seed:03d}.json").write_text(
                    json.dumps(
                        {"seed": seed, "bin": k, "points": data}, separators=(",", ":")
                    )
                    + "\n"
                )
            if i % 40 == 0:
                print(i, flush=True)
    for n, bins in counts.items():
        print(n, len(bins), min(bins), max(bins))
