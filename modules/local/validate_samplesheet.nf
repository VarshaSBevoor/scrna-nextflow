/*
========================================================================================
    MODULE: VALIDATE_SAMPLESHEET
========================================================================================
*/

process VALIDATE_SAMPLESHEET {
    tag "$samplesheet"
    label 'process_low'

    container 'quay.io/biocontainers/python:3.11'

    input:
    path samplesheet

    output:
    path 'validated_samplesheet.csv', emit: samplesheet

    script:
    """
    #!/usr/bin/env python3

    import csv
    import sys
    import os

    REQUIRED_COLS = {'sample', 'fastq_dir'}
    OPTIONAL_COLS = {'fastq_1', 'fastq_2', 'library_type', 'expected_cells'}
    VALID_LIBRARY_TYPES = {
        'Gene Expression', '10x_v2', '10x_v3', '10x_v3.1',
        'Single Cell 5\\' R1 Only', 'Single Cell 5\\' PE',
        'Single Cell Multiome ATAC', 'Single Cell Multiome GEX'
    }

    errors = []
    samples_seen = set()

    with open("${samplesheet}", 'r') as f:
        reader = csv.DictReader(f)
        header = set(reader.fieldnames or [])

        # Check required columns
        missing = REQUIRED_COLS - header
        if 'fastq_dir' not in header and not ({'fastq_1', 'fastq_2'} <= header):
            errors.append(
                "Samplesheet must contain either 'fastq_dir' OR both 'fastq_1' and 'fastq_2'"
            )

        rows = list(reader)

    if errors:
        for e in errors:
            print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(1)

    # Write validated samplesheet
    with open("${samplesheet}", 'r') as fi, open('validated_samplesheet.csv', 'w', newline='') as fo:
        reader = csv.DictReader(fi)
        writer = csv.DictWriter(fo, fieldnames=reader.fieldnames)
        writer.writeheader()
        for row in reader:
            sample = row.get('sample', '').strip()
            if not sample:
                errors.append(f"Empty sample name found in row: {row}")
                continue
            if sample in samples_seen:
                errors.append(f"Duplicate sample ID: '{sample}'")
            samples_seen.add(sample)

            lib = row.get('library_type', 'Gene Expression')
            if lib and lib not in VALID_LIBRARY_TYPES:
                print(f"WARNING: Unrecognised library_type '{lib}' for sample '{sample}'")

            writer.writerow(row)

    if errors:
        for e in errors:
            print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(1)

    print(f"Samplesheet validated: {len(samples_seen)} samples found.")
    """
}
