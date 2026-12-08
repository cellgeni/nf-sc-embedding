#!/usr/bin/env python3
"""Decide whether `adata concat` adds a label column.

    adata_concat_label.py NAME INPUT...

Prints `--label NAME` when no input has obs column NAME, and nothing when every input has it (their own column is
kept; adata-cli refuses a label that collides with a column). Fails when only some inputs have it, since the
concatenated column would then be half theirs and half the label.
"""

import os
import sys


def has_column(path, name):
    if str(path).rstrip("/").endswith(".zarr") or os.path.isdir(path):
        import zarr

        return name in zarr.open(str(path), mode="r")["obs"]
    import h5py

    with h5py.File(path, "r") as handle:
        obs = handle["obs"]
        return name in obs and name != obs.attrs.get("_index")


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    name, paths = argv[0], argv[1:]
    present = {path: has_column(path, name) for path in paths}
    if all(present.values()):
        print(f"every input has obs['{name}']: kept as it is, no label added", file=sys.stderr)
        return 0
    if any(present.values()):
        having = [p for p, found in present.items() if found]
        sys.exit(f"obs['{name}'] is in {len(having)} of {len(paths)} inputs ({', '.join(having)}): "
                 f"drop it from them, or pool them under another batch key")
    print(f"--label {name}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
