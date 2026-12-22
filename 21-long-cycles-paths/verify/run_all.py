"""Run all arithmetic checks with assertions enabled."""
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CHECKS = ("coefficients", "anchors", "sparse", "five", "affine", "general",
          "variance", "groups", "extension", "rounding", "large", "limits",
          "paths", "thirteen", "weighted", "intersections")


def main():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    for name in CHECKS:
        print("\n---", name, "---", flush=True)
        subprocess.run([sys.executable, "-B", "-X", "utf8", str(HERE/(name+".py"))],
                       cwd=HERE, check=True)
    print(f"\nAll {len(CHECKS)} checks passed.")


if __name__ == "__main__":
    main()
