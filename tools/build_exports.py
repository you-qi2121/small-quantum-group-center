"""Regenerate portable exports from the canonical JSON, without changing evidence."""
from pathlib import Path
import csv
import json
import sqlite3

ROOT = Path(__file__).resolve().parents[1]
FIELDS = ['id', 'lie_type', 'm', 'block', 'parabolic_subset', 'dimension',
          'invariant_dimension', 'g_action', 'status', 'source', 'source_url']

def main():
    records = json.loads((ROOT / 'data/centers.json').read_text(encoding='utf-8'))['records']
    with (ROOT / 'data/centers.csv').open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(records)
    with sqlite3.connect(ROOT / 'data/centers.sqlite') as db:
        db.execute('DROP TABLE IF EXISTS centers')
        db.execute('CREATE TABLE centers (id TEXT PRIMARY KEY, lie_type TEXT, m INTEGER, block TEXT, dimension INTEGER, invariant_dimension INTEGER, status TEXT, record_json TEXT NOT NULL)')
        db.executemany('INSERT INTO centers VALUES (?,?,?,?,?,?,?,?)', [
            (r['id'], r['lie_type'], r['m'], r['block'], r['dimension'],
             r['invariant_dimension'], r['status'], json.dumps(r)) for r in records])
    print(f'Exported {len(records)} records to CSV and SQLite.')

if __name__ == '__main__':
    main()
