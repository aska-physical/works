"""Write the deterministic structural certificate to standard output."""

import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cancellation
import columns
import vessels


def generate():
    return {
        "vessels": vessels.generate(),
        "columns": columns.generate(),
        "binary32": cancellation.generate(),
    }


if __name__ == "__main__":
    print(json.dumps(generate(), indent=2, sort_keys=True, allow_nan=False))
