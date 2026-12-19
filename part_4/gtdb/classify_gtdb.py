import csv

taxonomy_file = "gtdb_taxonomy_r232.tsv"
blast_file = "zotu_gtdb_blast.tsv"
fasta_file = "../results/pilot/zotus_no_chimeras.fasta"
output_file = "zotu_gtdb_taxonomy.tsv"

taxonomy = {}

with open(taxonomy_file) as f:
    for line in f:
        parts = line.rstrip().split("\t", 1)
        if len(parts) == 2:
            taxonomy[parts[0]] = parts[1]

queries = []

with open(fasta_file) as f:
    for line in f:
        if line.startswith(">"):
            queries.append(line[1:].split()[0])

best_hits = {}

with open(blast_file) as f:
    for line in f:
        p = line.rstrip().split("\t")
        if len(p) != 7:
            continue

        query, ref, identity, length, qlen, evalue, bitscore = p
        coverage = float(length) / float(qlen) * 100

        hit = {
            "ref": ref,
            "identity": float(identity),
            "coverage": coverage,
            "evalue": evalue,
            "bitscore": float(bitscore)
        }

        if query not in best_hits or (
            hit["bitscore"], hit["identity"], hit["coverage"]
        ) > (
            best_hits[query]["bitscore"],
            best_hits[query]["identity"],
            best_hits[query]["coverage"]
        ):
            best_hits[query] = hit

with open(output_file, "w") as f:
    writer = csv.writer(f, delimiter="\t")
    writer.writerow([
        "ZOTU_ID", "GTDB_reference", "Percent_identity",
        "Query_coverage", "E_value", "Bit_score", "GTDB_taxonomy",
        "Match_status"
    ])

    for query in queries:
        hit = best_hits.get(query)

        if hit:
            writer.writerow([
                query, hit["ref"], hit["identity"],
                round(hit["coverage"], 2), hit["evalue"],
                hit["bitscore"], taxonomy.get(hit["ref"], "Taxonomy_not_found"),
                "Matched"
            ])
        else:
            writer.writerow([
                query, "NA", "NA", "NA", "NA", "NA",
                "Unclassified", "No_match"
            ])

print("DONE")
print("Total ZOTUs:", len(queries))
print("ZOTUs with BLAST matches:", len(best_hits))
print("ZOTUs without matches:", len(queries) - len(best_hits))
print("Output:", output_file)
