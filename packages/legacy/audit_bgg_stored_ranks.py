"""Recheck archived modular BGG matrices and retain nonsingular minors.

This verifies finite-field statements only. A characteristic-zero deduction
also uses the construction and lifting conditions in audit_bgg_notes.md.
"""

import hashlib
import json
from pathlib import Path

import numpy as np


def rank_minor(matrix, prime):
    a = np.array(matrix, dtype=np.int64, copy=True) % prime
    original_rows = list(range(a.shape[0]))
    pivot_rows, pivot_columns = [], []
    position = 0
    for column in range(a.shape[1]):
        candidates = np.flatnonzero(a[position:, column])
        if not len(candidates):
            continue
        row = position + int(candidates[0])
        a[[position, row]] = a[[row, position]]
        original_rows[position], original_rows[row] = original_rows[row], original_rows[position]
        pivot_rows.append(original_rows[position])
        pivot_columns.append(column)
        inverse = pow(int(a[position, column]), -1, prime)
        a[position] = a[position] * inverse % prime
        factors = a[position + 1:, column].copy()
        a[position + 1:] = (a[position + 1:] - factors[:, None] * a[position]) % prime
        position += 1
        if position == min(a.shape):
            break

    minor = np.array(matrix[np.ix_(pivot_rows, pivot_columns)], dtype=np.int64, copy=True) % prime
    determinant = 1
    for column in range(len(pivot_columns)):
        candidates = np.flatnonzero(minor[column:, column])
        if not len(candidates):
            raise AssertionError("Chosen pivot minor is singular")
        row = column + int(candidates[0])
        if row != column:
            minor[[column, row]] = minor[[row, column]]
            determinant = -determinant
        pivot = int(minor[column, column])
        determinant = determinant * pivot % prime
        minor[column] = minor[column] * pow(pivot, -1, prime) % prime
        factors = minor[column + 1:, column].copy()
        minor[column + 1:] = (minor[column + 1:] - factors[:, None] * minor[column]) % prime
    return {"rank": position, "minor_rows": pivot_rows,
            "minor_columns": pivot_columns, "minor_determinant_mod_p": int(determinant % prime)}


def main():
    prime = 1000003
    result = {"prime": prime, "cases": []}
    for a, incoming_name, outgoing_name in [(10, "D7", "D8"), (9, "D6", "D7")]:
        path = Path(f"sl6_a{a}_exact_matrices_mod{prime}.npz")
        with np.load(path) as archive:
            incoming, outgoing = archive[incoming_name], archive[outgoing_name]
        incoming_proof = rank_minor(incoming, prime)
        outgoing_proof = rank_minor(outgoing, prime)
        composite_nonzero = int(np.count_nonzero((outgoing @ incoming) % prime))
        result["cases"].append({
            "a": a, "b": 2,
            "matrix_file": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "chain_dimensions": [incoming.shape[1], incoming.shape[0], outgoing.shape[0]],
            "incoming": incoming_proof, "outgoing": outgoing_proof,
            "nonzero_entries_of_composite": composite_nonzero,
            "cohomology_dimension_mod_p": int(incoming.shape[0] - incoming_proof["rank"] - outgoing_proof["rank"]),
        })
    Path("audit_bgg_stored_ranks.json").write_text(json.dumps(result, indent=2) + "\n")
    for case in result["cases"]:
        print({"a": case["a"], "dims": case["chain_dimensions"],
               "ranks": [case["incoming"]["rank"], case["outgoing"]["rank"]],
               "minor_determinants": [case["incoming"]["minor_determinant_mod_p"], case["outgoing"]["minor_determinant_mod_p"]],
               "composite_nonzero_entries": case["nonzero_entries_of_composite"],
               "cohomology_mod_p": case["cohomology_dimension_mod_p"]})


if __name__ == "__main__":
    main()
