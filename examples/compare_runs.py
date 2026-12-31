"""Compare ReaxTools output directories. Defaults match test/energetic.xyz."""

import argparse
import csv
from collections import Counter
from pathlib import Path
import sys


def rows(root, name):
    with (root / name).open(newline="") as source:
        yield from csv.DictReader(source)


def reactions(root):
    for r in rows(root, "reaction_events.csv"):
        left = tuple(sorted(r["reactant_formulas"].split(";")))
        right = tuple(sorted(r["product_formulas"].split(";")))
        yield int(r["frame"]), left, right


def read_run(root, species, bonds, channel):
    settings = {}
    for line in (root / "reax_tools.log").read_text().splitlines():
        key, sep, value = line.partition(" = ")
        if sep:
            settings[key] = value
    if settings.get("reaction_events") == "disabled":
        raise ValueError(f"{root} needs reaction tracking enabled")
    if int(settings.get("incomplete_frames_skipped", 0)):
        print(
            f"Warning: {root} has skipped frames. Check the time windows.",
            file=sys.stderr,
        )

    n = int(settings["frames"])
    if n < 1:
        raise ValueError(f"{root} has no frames")
    # Structure IDs are strings. Sum isomers only for the requested formulas.
    labels = {r["id"]: r["formula"] for r in rows(root, "molecules.csv")}
    selected = [(i, label) for i, label in labels.items() if label in species]
    counts = {label: [] for label in species}
    for r in rows(root, "species_count.csv"):
        total = Counter()
        for i, label in selected:
            total[label] += int(r[i])
        for label in species:
            counts[label].append(total[label])

    links = {name: [] for name in bonds}
    for r in rows(root, "bond_count.csv"):
        for name in bonds:
            if name not in r:
                raise ValueError(
                    f"{root} has no bond column {name}. Use --bonds with names from bond_count.csv"
                )
            links[name].append(int(r[name]))
    if any(len(s) != n for s in [*counts.values(), *links.values()]):
        raise ValueError(f"{root} has inconsistent frame counts")

    # Index zero represents the interval from the first to the second frame.
    events = [0] * (n - 1)
    directions = [0, 0]
    for end, left, right in reactions(root):
        if not 2 <= end <= n:
            raise ValueError(f"{root} has an event outside the trajectory")
        events[end - 2] += 1
        event = left, right
        if event == channel:
            directions[0] += 1
        elif event == channel[::-1]:
            directions[1] += 1

    flow = Counter()
    for r in rows(root, "transfer_flow.csv"):
        flow[r["source_formula"], r["target_formula"]] += int(r["atom_transfer"])
    return counts, links, events, directions, flow


def summarize(root, data, tail, channel, edge):
    counts, links, events, directions, flow = data
    if tail > len(events) + 1:
        raise ValueError(f"{root} is shorter than --tail {tail}")
    result = {"run": str(root), "frames": len(events) + 1}
    for name, values in counts.items():
        result[name + "_start"] = values[0]
        result[name + "_end"] = values[-1]
        if tail > 1:
            result[f"{name}_last{tail}_mean"] = round(sum(values[-tail:]) / tail, 4)
    for name, values in links.items():
        result[name + "_change"] = values[-1] - values[0]
    result["events"] = sum(events)
    left, right = ("+".join(s) for s in channel)
    result[f"{left}->{right}"] = directions[0]
    result[f"{right}->{left}"] = directions[1]
    result[f"{edge[0]}->{edge[1]}_net_atoms"] = flow[edge] - flow[edge[::-1]]
    return result


SPECIES = "H4N,H3N,H2O,N3O4,NO2,N2"
BONDS = "N-H,O-H,N-N"
CHANNEL = "H3N+N3O3=H3N4O3"


def parse_channel(text):
    sides = tuple(tuple(sorted(s.split("+"))) for s in text.split("="))
    if len(sides) != 2 or any("" in s for s in sides) or sides[0] == sides[1]:
        raise ValueError("Use two distinct sides, e.g. --channel H3N+N3O3=H3N4O3")
    return sides


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, nargs="+")
    parser.add_argument(
        "--tail", type=int, default=1, help="Also average the last N frames"
    )
    parser.add_argument("--species", default=SPECIES, help="Comma-separated formulas")
    parser.add_argument(
        "--bonds", default=BONDS, help="Comma-separated bond_count.csv columns"
    )
    parser.add_argument(
        "--channel",
        default=CHANNEL,
        help="Full reaction A+B=C, repeat formulas for coefficients",
    )
    parser.add_argument(
        "--edge", default="H4N,H3N", help="Source,target formulas for net transfer"
    )
    args = parser.parse_args()
    species, bonds, edge = (
        tuple(t.split(",")) for t in (args.species, args.bonds, args.edge)
    )
    if len(edge) != 2 or len(set(edge)) != 2 or "" in edge:
        parser.error("--edge needs two distinct formulas")
    if (
        args.tail < 1
        or "" in species + bonds
        or len(set(species + bonds)) != len(species + bonds)
    ):
        parser.error("Use a positive --tail and distinct nonempty column names")
    try:
        channel = parse_channel(args.channel)
        results = []
        for root in args.runs:
            data = read_run(root, species, bonds, channel)
            results.append(summarize(root, data, args.tail, channel, edge))
    except (OSError, KeyError, ValueError, csv.Error) as exc:
        parser.error(str(exc))
    writer = csv.DictWriter(
        sys.stdout, fieldnames=list(results[0]), lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(results)


if __name__ == "__main__":
    main()
