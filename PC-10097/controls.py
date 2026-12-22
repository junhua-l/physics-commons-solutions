"""Check that the verifier rejects corrupted data and a spurious Cholesky factor."""

import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
import verify


def reject(obj, reason):
    try:
        verify.verify_record(json.dumps(obj))
    except ValueError as error:
        if str(error) == reason:
            return
        raise
    raise RuntimeError("accepted invalid input: " + reason)


if __name__ == "__main__":
    with Path(__file__).with_name("centers.jsonl").open(encoding="utf-8") as data:
        row = next(data)
    verify.verify_record(row)
    obj = json.loads(row)
    obj["points"][1][1] = 1
    reject(obj, "rotation gauge")
    obj = json.loads(row)
    obj["points"][-1] = obj["points"][-2]
    reject(obj, "distance")
    obj = json.loads(row)
    obj["points"][-1][0] += 10**21
    reject(obj, "gradient norm")
    obj = json.loads(row)
    obj["bin"] += 1
    reject(obj, "wrong energy bin")
    with patch.object(np.linalg, "cholesky", side_effect=np.zeros_like):
        reject(json.loads(row), "Cholesky error")
    print(
        "PASS negative controls: anchor, collision, displacement, energy bin, zero factor"
    )
