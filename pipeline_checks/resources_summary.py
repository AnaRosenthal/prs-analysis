import re
import sys
import numpy as np
import pandas as pd

trace_file = sys.argv[1]
df = pd.read_csv(trace_file, sep="\t")


def to_seconds(text):
    # Convert "1h 2m 3.4s", "53.1s" or "120ms" to seconds
    units = {"d": 86400, "h": 3600, "m": 60, "s": 1, "ms": 0.001}
    parts = re.findall(r"([\d.]+)\s*(ms|d|h|m|s)", str(text))
    if not parts:
        return np.nan
    return sum(float(number) * units[unit] for number, unit in parts)


def to_gb(text):
    # Convert "35.4 MB" or "2.3 GB" to GB
    units = {"B": 1 / 1024**3, "KB": 1 / 1024**2, "MB": 1 / 1024, "GB": 1, "TB": 1024}
    found = re.search(r"([\d.]+)\s*(TB|GB|MB|KB|B)", str(text))
    if not found:
        return np.nan
    return float(found.group(1)) * units[found.group(2)]


# Process type = last two parts of the name, without the "(sample)" tag
name = df["name"].str.replace(r"\s*\(.*\)\s*$", "", regex=True)
df["process"] = name.str.split(":").str[-2:].str.join(":")
df["realtime_min"] = df["realtime"].map(to_seconds) / 60
df["rss_gb"] = df["peak_rss"].map(to_gb)

table = df.groupby("process").agg(
    tasks=("task_id", "count"),
    max_rss_gb=("rss_gb", "max"),
    max_task_min=("realtime_min", "max"),
    total_min=("realtime_min", "sum"),
).sort_values("total_min", ascending=False)

print("tasks:", len(df), " not completed:", int((df["status"] != "COMPLETED").sum()))
print(table.round(2).to_string())
