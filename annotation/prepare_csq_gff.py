import gzip
from collections import defaultdict

source = "annotation/GCF_000009045.1_ASM904v1_genomic.gff.gz"
output = "annotation/bcftools_csq.gff"

genes = {}
cds_groups = defaultdict(list)

def attributes(field):
    result = {}
    for item in field.strip().split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            result[key] = value
    return result

with gzip.open(source, "rt") as handle:
    for line in handle:
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9:
            continue

        chrom, source_name, feature, start, end, score, strand, phase, attr = fields
        a = attributes(attr)

        if feature == "gene":
            old_id = a.get("ID")
            if old_id:
                genes[old_id] = fields

        elif feature == "CDS":
            parent = a.get("Parent", "").split(",")[0]
            protein = a.get("protein_id") or a.get("ID", "").replace("cds-", "")
            if parent and protein:
                cds_groups[(parent, protein)].append(fields)

# Build gene, transcript and CDS records using BCFtools' expected ID structure.
gene_records = {}
transcript_records = {}
cds_records = []

for (old_parent, protein), segments in cds_groups.items():
    original_gene = genes.get(old_parent)

    if original_gene:
        ga = attributes(original_gene[8])
        gene_name = ga.get("Name") or ga.get("gene") or old_parent
        locus = ga.get("locus_tag") or old_parent.replace("gene-", "")
        gene_start = original_gene[3]
        gene_end = original_gene[4]
        chrom = original_gene[0]
        strand = original_gene[6]
        source_name = original_gene[1]
    else:
        ga = {}
        gene_name = old_parent.replace("gene-", "")
        locus = gene_name
        chrom = segments[0][0]
        source_name = segments[0][1]
        strand = segments[0][6]
        gene_start = str(min(int(x[3]) for x in segments))
        gene_end = str(max(int(x[4]) for x in segments))

    gene_id = "gene:" + locus
    transcript_id = "transcript:" + protein

    gene_records[gene_id] = [
        chrom, source_name, "gene", gene_start, gene_end, ".",
        strand, ".", f"ID={gene_id};Name={gene_name};biotype=protein_coding"
    ]

    tx_start = str(min(int(x[3]) for x in segments))
    tx_end = str(max(int(x[4]) for x in segments))
    transcript_records[transcript_id] = [
        chrom, source_name, "transcript", tx_start, tx_end, ".",
        strand, ".", f"ID={transcript_id};Parent={gene_id};biotype=protein_coding"
    ]

    for segment in segments:
        cds_records.append([
            segment[0], segment[1], "CDS", segment[3], segment[4],
            segment[5], segment[6], segment[7],
            f"Parent={transcript_id}"
        ])

records = list(gene_records.values()) + list(transcript_records.values()) + cds_records
records.sort(key=lambda x: (x[0], int(x[3]), {"gene": 0, "transcript": 1, "CDS": 2}[x[2]]))

with open(output, "w") as out:
    out.write("##gff-version 3\n")
    for record in records:
        out.write("\t".join(record) + "\n")

print("Created:", output)
print("Genes:", len(gene_records))
print("Transcripts:", len(transcript_records))
print("CDS segments:", len(cds_records))
