"""Fail closed on feature changes, missing sites or malformed outputs."""
import argparse
import csv
import json
from reference import OUTPUT


def load(path):
    with open(path, newline='') as h:
        reader = csv.DictReader(h, delimiter='\t')
        if reader.fieldnames != OUTPUT:
            raise ValueError('invalid feature schema')
        data = {}
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError('invalid feature row')
            site = row.pop('site')
            if site in data:
                raise ValueError('duplicate site')
            values = [int(row[k]) for k in OUTPUT[1:]]
            if any(v < 0 for v in values):
                raise ValueError('negative statistic')
            data[site] = values
        return data


def compare(expected, actual):
    left, right = load(expected), load(actual)
    missing = sorted(left.keys() - right.keys())
    extra = sorted(right.keys() - left.keys())
    changed = sorted(k for k in left.keys() & right.keys() if left[k] != right[k])
    return {'passed': not (missing or extra or changed), 'sites': len(left),
            'missing': missing, 'extra': extra, 'changed': changed}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('expected')
    p.add_argument('actual')
    p.add_argument('--json', dest='json_path')
    a = p.parse_args()
    result = compare(a.expected, a.actual)
    if a.json_path:
        with open(a.json_path, 'w') as h:
            json.dump(result, h, indent=2)
    print(json.dumps(result))
    raise SystemExit(0 if result['passed'] else 1)
