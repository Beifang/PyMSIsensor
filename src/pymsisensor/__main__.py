"""Module entrypoint for ``python -m pymsisensor`` compatibility runs."""

from .cli import main


if __name__ == "__main__":
    raise SystemExit(main())
