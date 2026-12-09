"""Run the root generator. Same as `python -m rootgen`; use `python main.py gui` for the interface."""
import sys

from rootgen.cli import main

if __name__ == "__main__":
    sys.exit(main())
