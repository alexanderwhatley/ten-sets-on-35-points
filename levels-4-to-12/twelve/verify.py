"""Replay all small certificates in one command."""
import check_algebra
import check_core
import check_graph
import check_periods
import open_cells


def main():
    if not __debug__:
        raise RuntimeError("Run Python in its standard mode to retain the inherited assertions.")
    count = check_core.check()
    print(f"All {count} integer deletion drawings on 49 sites realize their slope orders.")
    check_algebra.verify()
    open_cells.verify()
    check_graph.check_local()
    check_graph.check_global_input()
    check_periods.verify()


if __name__ == "__main__":
    main()
