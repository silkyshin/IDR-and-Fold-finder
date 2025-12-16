import sys
import os

def extract_idrs(pdb_path, threshold=50.0, max_gap=1):
    """
    Extracts intrinsically disordered regions (IDRs) from a PDB file.
    Residues with B-factor < threshold are considered disordered.
    max_gap allows bridging small gaps within IDRs.
    """
    protein_name = os.path.splitext(os.path.basename(pdb_path))[0]

    low_conf_residues = set()

    with open(pdb_path, "r") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue

            res_id = int(line[22:26].strip())
            bfactor = float(line[60:66].strip())

            if bfactor < threshold:
                low_conf_residues.add(res_id)

    if not low_conf_residues:
        return protein_name, []

    sorted_res = sorted(low_conf_residues)

    idrs = []
    start = sorted_res[0]
    prev = sorted_res[0]

    for r in sorted_res[1:]:
        if r - prev <= max_gap + 1:
            # still part of the same IDR
            prev = r
        else:
            # break and start new IDR
            idrs.append([start, prev])
            start = r
            prev = r

    # last IDR
    idrs.append([start, prev])

    return protein_name, idrs


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python idrfinder.py <file.pdb>")
        sys.exit(1)

    pdb_file = sys.argv[1]
    protein, idrs = extract_idrs(pdb_file)

    print(f"{protein}:")
    for start, end in idrs:
        print(f" - [{start},{end}]")
