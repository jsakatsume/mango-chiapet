from collections.abc import Sequence
from os import PathLike

type _Path = str | PathLike[str]

def classify_and_trim_fastq(
    inputs: Sequence[tuple[_Path, _Path]],
    directory: _Path,
    linker_a: str,
    linker_b: str | None,
    length_bounds: tuple[int, int],
    keep_empty: bool,
) -> tuple[int, int, int, int]: ...
def build_and_deduplicate_bedpe(
    sam1: _Path, sam2: _Path, directory: _Path
) -> tuple[int, int, int, int, int]: ...

parse_fastq = classify_and_trim_fastq
build_bedpe = build_and_deduplicate_bedpe
