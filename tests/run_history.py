import json


def records(path, event=None):
    rows = [json.loads(line) for line in path.read_text().splitlines()]
    return [row for row in rows if event is None or row["event"] == event]


def analysis_files(paths, log):
    return {path: path.read_bytes() for path in paths if path != log}
