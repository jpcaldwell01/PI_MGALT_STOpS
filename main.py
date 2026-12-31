"""Run a mission. ``python -m mgalt_stops list`` shows all names, and examples/ holds a mission of your own."""

from mgalt_stops.cli import main

if __name__ == "__main__":
    main(["run", "demo_short"])
