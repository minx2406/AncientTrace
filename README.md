
# 🦣 AncientTrace

### Tracing Evolution Through Ancient DNA

AncientTrace is a computational biology and bioinformatics
project that compares the mitochondrial genomes of woolly
mammoths and modern elephants.

## Research Objective

To investigate genetic similarities and evolutionary
relationships between extinct and living elephant species
using comparative mitochondrial genomics.

## Dataset

Complete mitochondrial genome sequences retrieved from
NCBI RefSeq.

| Species | Accession | Length (bp) |
|---|---|---:|
| Woolly Mammoth | NC_007596.2 | 16770 |
| Asian Elephant | NC_005129.2 | 16902 |
| African Elephant | NC_000934.1 | 16866 |

## Methodology

1. Biological sequence retrieval from NCBI
2. FASTA parsing using Biopython
3. Nucleotide composition and GC content analysis
4. Global pairwise sequence alignment
5. Genetic distance matrix construction
6. UPGMA evolutionary tree construction
7. Scientific data visualisation

## Research Results

| Species Comparison | Sequence Identity |
|---|---:|
| Mammoth vs Asian Elephant | 94.85% |
| Mammoth vs African Elephant | 94.54% |
| Asian vs African Elephant | 94.81% |

The results support a closer mitochondrial relationship
between woolly mammoths and Asian elephants.

## Evolutionary Tree

![Evolutionary Tree](results/evolutionary_tree.png)

## Genetic Similarity Heatmap

![Similarity Heatmap](results/similarity_heatmap.png)

## Application Features

- Interactive species comparison
- Mitochondrial genome statistics
- Genetic similarity heatmap
- Genetic distance matrix
- Evolutionary tree visualisation
- Downloadable research results

## Technologies Used

- Python
- Biopython
- Pandas
- Matplotlib
- Streamlit

## Installation

```bash
python3 -m pip install -r requirements.txt
```

## Run Analysis

```bash
python3 analysis.py
```

## Run Application

```bash
python3 -m streamlit run app.py
```

## Scientific Limitations

- Only mitochondrial genomes were analysed.
- One reference genome per species was used.
- UPGMA assumes a constant evolutionary rate.
- Pairwise distances are uncorrected for multiple substitutions.
- Results represent an exploratory educational analysis.

## Data Sources

- [Woolly Mammoth](https://www.ncbi.nlm.nih.gov/nuccore/NC_007596.2)
- [Asian Elephant](https://www.ncbi.nlm.nih.gov/nuccore/NC_005129.2)
- [African Elephant](https://www.ncbi.nlm.nih.gov/nuccore/NC_000934.1)

## Author

Muskan Bharti

B.Tech Biotechnology | JIIT Noida

Developed as a bioinformatics learning project
with AI-assisted coding.

## License

MIT License
## Live Application

[Launch AncientTrace](https://ancienttrace-minx.streamlit.app)