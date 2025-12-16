import sys
import os

def extract_domains(pdb_path, threshold=90.0, max_gap=1):
    protein_name = os.path.splitext(os.path.basename(pdb_path))[0]

    high_conf_residues = set()

    with open(pdb_path, "r") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue

            res_id = int(line[22:26].strip())
            bfactor = float(line[60:66].strip())

            if bfactor >= threshold:
                high_conf_residues.add(res_id)

    if not high_conf_residues:
        return protein_name, []

    sorted_res = sorted(high_conf_residues)

    domains = []
    start = sorted_res[0]
    prev = sorted_res[0]

    for r in sorted_res[1:]:
        if r - prev <= max_gap + 1:
            # still part of the same domain (gap-bridging)
            prev = r
        else:
            # break and start new domain
            domains.append([start, prev])
            start = r
            prev = r

    # last domain
    domains.append([start, prev])

    return protein_name, domains


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python find_domains.py <file.pdb>")
        sys.exit(1)

    pdb_file = sys.argv[1]
    protein, domains = extract_domains(pdb_file)

    print(f"{protein}:")
    for start, end in domains:
        print(f" - [{start},{end}]")
