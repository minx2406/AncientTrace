
import streamlit as st
import pandas as pd
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction
from pathlib import Path

BASE_DIR = Path(__file__).parent
DATA_DIR = BASE_DIR / "data"
RESULTS_DIR = BASE_DIR / "results"

st.set_page_config(
    page_title="AncientTrace",
    page_icon="🦣",
    layout="wide"
)

st.title("🦣 AncientTrace")
st.subheader("Tracing Evolution Through Ancient DNA")

st.write(
    "Comparative mitochondrial genomics of woolly "
    "mammoths and modern elephants."
)

files = {
    "Woolly Mammoth": "mammoth.fasta",
    "Asian Elephant": "asian_elephant.fasta",
    "African Elephant": "african_elephant.fasta"
}

# Load biological data
records = []

for species, filename in files.items():
    record = SeqIO.read(DATA_DIR / filename, "fasta")

    records.append({
        "Species": species,
        "Accession": record.id,
        "Length (bp)": len(record.seq),
        "GC Content (%)": round(
            gc_fraction(record.seq) * 100, 2
        )
    })

df = pd.DataFrame(records)

# Load saved analysis
distance = pd.read_csv(
    RESULTS_DIR / "distance_matrix.csv",
    index_col=0
)

similarity = (1 - distance) * 100

# Dashboard metrics
col1, col2, col3 = st.columns(3)

col1.metric("Species Analysed", len(files))
col2.metric(
    "Mammoth–Asian Identity",
    f"{similarity.loc['Woolly Mammoth', 'Asian Elephant']:.2f}%"
)
col3.metric(
    "Mammoth Genome",
    f"{df.iloc[0]['Length (bp)']:,} bp"
)

st.divider()

# Dashboard tabs
tab1, tab2, tab3, tab4 = st.tabs([
    "Genome Overview",
    "DNA Comparison",
    "Evolutionary Tree",
    "Research Findings"
])

with tab1:
    st.header("Mitochondrial Genome Statistics")

    st.dataframe(df, hide_index=True)

    st.subheader("Genome Length Comparison")

    st.bar_chart(
        df.set_index("Species")["Length (bp)"]
    )

    st.subheader("GC Content Comparison")

    st.bar_chart(
        df.set_index("Species")["GC Content (%)"]
    )

with tab2:
    st.header("Compare Two Species")

    col1, col2 = st.columns(2)

    species1 = col1.selectbox(
        "First Species", list(files.keys())
    )

    species2 = col2.selectbox(
        "Second Species",
        list(files.keys()),
        index=1
    )

    identity = similarity.loc[species1, species2]

    st.metric(
        "DNA Sequence Identity",
        f"{identity:.2f}%"
    )

    st.progress(float(identity / 100))

    st.metric(
        "Genetic Distance",
        f"{distance.loc[species1, species2]:.4f}"
    )

    st.subheader("Genetic Similarity Heatmap")

    st.image(
        str(RESULTS_DIR / "similarity_heatmap.png")
    )

    st.subheader("Genetic Distance Matrix")

    st.dataframe(distance.round(4))

with tab3:
    st.header("Mitochondrial Evolutionary Tree")

    st.image(
        str(RESULTS_DIR / "evolutionary_tree.png")
    )

    st.write(
        "Tree constructed using UPGMA from "
        "pairwise mitochondrial sequence distances."
    )

    st.download_button(
        "Download Newick Tree",
        data=(RESULTS_DIR / "evolutionary_tree.nwk").read_bytes(),
        file_name="evolutionary_tree.nwk"
    )

with tab4:
    st.header("Research Findings")

    mammoth_distances = distance.loc[
        "Woolly Mammoth"
    ].drop("Woolly Mammoth")

    closest = mammoth_distances.idxmin()

    st.success(
        f"Closest modern elephant in our dataset: {closest}"
    )

    st.write(
        "The results support a closer mitochondrial "
        "relationship between woolly mammoths and "
        "Asian elephants than African elephants."
    )

    st.subheader("Scientific Limitations")

    st.write(
        "- Only mitochondrial genomes were analysed.\n"
        "- One reference genome per species was used.\n"
        "- UPGMA assumes a constant evolutionary rate.\n"
        "- Pairwise distances are uncorrected for "
        "multiple substitutions.\n"
        "- This is an exploratory educational analysis."
    )

    st.download_button(
        "Download Distance Matrix",
        data=distance.to_csv(),
        file_name="distance_matrix.csv",
        mime="text/csv"
    )

st.divider()

st.caption(
    "AncientTrace | Biotechnology and Bioinformatics "
    "Project | Data Source: NCBI RefSeq"
)
