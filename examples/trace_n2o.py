"""Read the bundled energetic.xyz example with --dump 1 --dumpxyz 1.

Compare the N2O inventory, event balance and identities of the actual atoms.
Requires only the Python standard library. Atom IDs are one-based here.
"""

from collections import Counter, defaultdict
from pathlib import Path
import argparse
import csv
import math
import re


def rows(root, name):
    with (root / name).open(newline="") as source:
        yield from csv.DictReader(source)


def bonds(file):
    """Undirected pairs of original IDs in a ReaxTools LAMMPS data dump."""
    with file.open() as src:
        for line in src:
            if line.strip() == "Bonds":
                break
        else:
            raise ValueError(f"No Bonds section in {file}")
        next(src)
        result = set()
        for line in src:
            if not line.strip():
                break
            result.add(tuple(sorted(map(int, line.split()[2:]))))
        return result


def frames(root):
    # Field offsets follow the Properties declaration in energetic.marked.xyz.
    with (root / "energetic.marked.xyz").open() as src:
        for number, line in enumerate(src, 1):
            header = next(src)
            if int(header.split("frame=")[-1]) != number:
                raise ValueError("Run the example with --dump 1 --dumpxyz 1")
            lattice = list(
                map(float, re.search(r'Lattice="([^"]+)"', header)[1].split())
            )
            if any(lattice[i] for i in (1, 2, 3, 5, 6, 7)):
                raise ValueError(
                    "This worked example assumes an orthorhombic periodic cell"
                )
            groups = defaultdict(list)
            element, xyz, formula = {}, {}, {}
            for _ in range(int(line)):
                fields = next(src).split()
                atom = int(fields[4])
                element[atom] = fields[0]
                xyz[atom] = tuple(map(float, fields[1:4]))
                groups[fields[5]].append(atom)
                formula[atom] = fields[8]
            # The molecule label is local to a frame. Compare sets of atom IDs.
            molecules = {frozenset(ids): formula[ids[0]] for ids in groups.values()}
            edges = bonds(root / f"frame_{number}.data")
            yield number, element, molecules, edges, xyz, lattice[::4]


def distance(xyz, box, i, j):
    delta = [x - y for x, y in zip(xyz[i], xyz[j])]
    return math.sqrt(sum((d - round(d / L) * L) ** 2 for d, L in zip(delta, box)))


def analyze(root):
    # Preserve the full decimal structure IDs. Several exceed 2**63.
    species = {r["id"]: r["formula"] for r in rows(root, "molecules.csv")}
    inventory = {}
    for row in rows(root, "species_count.csv"):
        counts = Counter()
        frame = int(row.pop("frame"))
        for key, value in row.items():
            if int(value):
                counts[species[key]] += int(value)
        inventory[frame] = counts

    balance, channels = Counter(), Counter()
    events = list(rows(root, "reaction_events.csv"))
    split_ids = []
    for event in events:
        start, end = [
            tuple(sorted(event[k + "_formulas"].split(";")))
            for k in ("reactant", "product")
        ]
        channels[start, end] += 1
        balance[int(event["frame"])] += end.count("N2O") - start.count("N2O")
        if start == ("HN3O3",) and end == ("HNO2", "N2O"):
            split_ids.append(event["event_id"])

    previous, seen, pairs, retained = set(), set(), set(), set()
    series, splits, contacts, examples = [], Counter(), [], []
    entries = exits = rapid = 0
    history = []
    for t, element, molecules, edges, xyz, box in frames(root):
        if inventory.get(t) != Counter(molecules.values()):
            raise ValueError(f"Marked XYZ and CSV disagree at frame {t}")
        if t == 1:
            initial = element
            continuous = edges.copy()
        if element != initial:
            raise ValueError("Atom IDs or elements changed")
        continuous.intersection_update(edges)
        current = {g for g, f in molecules.items() if f == "N2O"}
        if t > 1 and balance[t] != len(current) - len(previous):
            raise ValueError(f"Event balance failed at frame {t}")
        entries += len(current - previous)
        exits += len(previous - current)
        for g in sorted(current - seen, key=min):
            pair = tuple(sorted(i for i in g if element[i] == "N"))
            if pair not in pairs and pair in continuous:
                retained.add(pair)
            pairs.add(pair)
        seen.update(current)
        series.append((t, len(current), entries, len(seen)))
        if t in (8, 9, 10):
            contacts.append(
                (t, round(distance(xyz, box, 669, 831), 3), (669, 831) in edges)
            )

        if history:
            # Check single-parent splits without guessing which molecule an
            # event row denotes when multiple identical channels occur.
            before, old_edges = history[-1]
            for h, name in before.items():
                if name != "HN3O3":
                    continue
                for g in current:
                    if g < h and molecules.get(h - g) == "HNO2":
                        lost = [e for e in old_edges - edges if set(e) <= h]
                        gained = [e for e in edges - old_edges if set(e) <= h]
                        key = "other"
                        if len(lost) == 1 and not gained:
                            key = "-".join(sorted(element[i] for i in lost[0]))
                        splits[key] += 1
                        if t in (2, 9):
                            examples.append((t, sorted(g), sorted(h - g), lost))
        if len(history) == 2:
            # A + B -> C -> A + B with exactly the original atom memberships.
            earlier = history[0][0]
            for union, name in before.items():
                if name == "H3N3O":
                    for g in current:
                        if (
                            g < union
                            and earlier.get(g) == "N2O"
                            and earlier.get(union - g)
                            == molecules.get(union - g)
                            == "H3N"
                        ):
                            rapid += 1
        history = history[-1:] + [(molecules, edges)]
        previous = current
    if len(series) != len(inventory) or not series or series[0][1]:
        raise ValueError("Expected the complete example starting with zero N2O")
    return dict(
        inventory=inventory,
        series=series,
        events=len(events),
        entries=entries,
        exits=exits,
        unique=len(seen),
        pairs=len(pairs),
        retained=len(retained),
        rapid=rapid,
        contacts=contacts,
        examples=examples,
        split_ids=split_ids,
        splits=splits,
        associations=channels[("H3N", "N2O"), ("H3N3O",)],
        separations=channels[("H3N3O",), ("H3N", "N2O")],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "output", type=Path, help="Directory produced from test/energetic.xyz"
    )
    data = analyze(parser.parse_args().output)
    columns = ["N3O4", "H4N", "H3N", "H2O", "NO2", "N2O", "N2"]
    print("frame", *columns, "entries_to_date", "unique_to_date", sep="\t")
    for t, _, entries, unique in data["series"]:
        print(t, *(data["inventory"][t][x] for x in columns), entries, unique, sep="\t")
    for key, value in data.items():
        if key not in ("inventory", "series"):
            print(key, value)


if __name__ == "__main__":
    main()
