import argparse


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="mango-chiapet",
        description="Mango ChIA-PET analysis",
    )
    parser.parse_args()
    parser.print_help()
