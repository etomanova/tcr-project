#!/usr/bin/env python3
"""Convert mmCIF file to PDB format using BioPython."""

import argparse
from Bio.PDB import MMCIFParser, PDBIO


def main():
    parser = argparse.ArgumentParser(description="Convert mmCIF file to PDB format")
    parser.add_argument("-i", "--input", required=True, help="Input mmCIF file")
    parser.add_argument("-o", "--output", default=None, help="Output PDB file")
    args = parser.parse_args()

    if args.output is None:
        args.output = args.input.replace(".cif", ".pdb")

    mmcif_parser = MMCIFParser(QUIET=True)
    structure = mmcif_parser.get_structure("structure", args.input)

    io = PDBIO()
    io.set_structure(structure)
    io.save(args.output)

    print(f"Converted {args.input} -> {args.output}")


if __name__ == "__main__":
    main()
