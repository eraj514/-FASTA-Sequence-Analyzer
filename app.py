
import streamlit as st
import pandas as pd
import matplotlib.pyplot as plt
import re
from difflib import SequenceMatcher
from io import StringIO

st.set_page_config(
    page_title="FASTA Sequence Analyzer",
    page_icon="🧬",
    layout="wide"
)

st.markdown("""
<style>
.stApp {
    background-color: #f7f2ff;
}
h1, h2, h3 {
    color: #663399;
}
.stButton button {
    background-color: #663399;
    color: white;
    border-radius: 8px;
}
</style>
""", unsafe_allow_html=True)


st.title("🧬 FASTA Sequence Analyzer")
st.write("A Python-Based Bioinformatics Analysis Tool")
st.markdown("---")


# FASTA parser
def parse_fasta(file_content):
    sequences = []
    identifier = None
    description = ""
    sequence = ""

    for line in file_content.splitlines():
        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):
            if identifier is not None:
                sequences.append({
                    "Identifier": identifier,
                    "Description": description,
                    "Sequence": sequence.upper()
                })

            header = line[1:].strip()
            parts = header.split(maxsplit=1)
            identifier = parts[0] if parts else "Unknown"
            description = parts[1] if len(parts) > 1 else ""
            sequence = ""

        else:
            sequence += re.sub(r"\s+", "", line)

    if identifier is not None:
        sequences.append({
            "Identifier": identifier,
            "Description": description,
            "Sequence": sequence.upper()
        })

    return sequences


# Sequence analysis
def analyze_sequence(sequence):
    valid = set("ACGTN")
    is_valid = all(base in valid for base in sequence)

    length = len(sequence)

    counts = {
        "A": sequence.count("A"),
        "T": sequence.count("T"),
        "G": sequence.count("G"),
        "C": sequence.count("C"),
        "N": sequence.count("N")
    }

    gc_content = (
        ((counts["G"] + counts["C"]) / length) * 100
        if length else 0
    )

    at_content = (
        ((counts["A"] + counts["T"]) / length) * 100
        if length else 0
    )

    return {
        "Valid": is_valid,
        "Length": length,
        "A": counts["A"],
        "T": counts["T"],
        "G": counts["G"],
        "C": counts["C"],
        "N": counts["N"],
        "GC Content (%)": round(gc_content, 2),
        "AT Content (%)": round(at_content, 2)
    }


# Complement
def complement(sequence):
    return sequence.translate(
        str.maketrans("ATGCN", "TACGN")
    )


# Transcription
def transcribe(sequence):
    return sequence.replace("T", "U")


# Translation
def translate(sequence):
    codon_table = {
        "TTT":"F", "TTC":"F", "TTA":"L", "TTG":"L",
        "TCT":"S", "TCC":"S", "TCA":"S", "TCG":"S",
        "TAT":"Y", "TAC":"Y", "TAA":"*", "TAG":"*",
        "TGT":"C", "TGC":"C", "TGA":"*", "TGG":"W",
        "CTT":"L", "CTC":"L", "CTA":"L", "CTG":"L",
        "CCT":"P", "CCC":"P", "CCA":"P", "CCG":"P",
        "CAT":"H", "CAC":"H", "CAA":"Q", "CAG":"Q",
        "CGT":"R", "CGC":"R", "CGA":"R", "CGG":"R",
        "ATT":"I", "ATC":"I", "ATA":"I", "ATG":"M",
        "ACT":"T", "ACC":"T", "ACA":"T", "ACG":"T",
        "AAT":"N", "AAC":"N", "AAA":"K", "AAG":"K",
        "AGT":"S", "AGC":"S", "AGA":"R", "AGG":"R",
        "GTT":"V", "GTC":"V", "GTA":"V", "GTG":"V",
        "GCT":"A", "GCC":"A", "GCA":"A", "GCG":"A",
        "GAT":"D", "GAC":"D", "GAA":"E", "GAG":"E",
        "GGT":"G", "GGC":"G", "GGA":"G", "GGG":"G"
    }

    protein = ""

    for i in range(0, len(sequence) - 2, 3):
        codon = sequence[i:i+3]

        if codon in codon_table:
            amino_acid = codon_table[codon]

            if amino_acid == "*":
                break

            protein += amino_acid
        else:
            protein += "X"

    return protein


# File upload
uploaded_file = st.file_uploader(
    "Upload your FASTA file",
    type=["fasta", "fa", "txt"]
)

if uploaded_file is not None:

    content = uploaded_file.getvalue().decode(
        "utf-8", errors="replace"
    )

    sequences = parse_fasta(content)

    if not sequences:
        st.error("No FASTA sequences found. Check your file.")
        st.stop()

    st.success("FASTA file uploaded successfully!")

    st.subheader("1. File Summary")

    col1, col2 = st.columns(2)

    with col1:
        st.metric("Total Sequences", len(sequences))

    with col2:
        st.metric("File Name", uploaded_file.name)

    results = []

    for item in sequences:
        result = analyze_sequence(item["Sequence"])

        results.append({
            "Identifier": item["Identifier"],
            "Description": item["Description"],
            **result
        })

    df = pd.DataFrame(results)

    st.subheader("2. Sequence Information")
    st.dataframe(df, use_container_width=True)

    st.subheader("3. Select a Sequence")

    selected_id = st.selectbox(
        "Choose a sequence",
        [item["Identifier"] for item in sequences]
    )

    selected = next(
        item for item in sequences
        if item["Identifier"] == selected_id
    )

    dna = selected["Sequence"]
    analysis = analyze_sequence(dna)

    if not analysis["Valid"]:
        st.warning(
            "This sequence contains characters outside A, T, G, C and N. "
            "Some DNA analyses may not be reliable."
        )

    st.subheader("4. Nucleotide Composition")

    st.write({
        "Adenine (A)": analysis["A"],
        "Thymine (T)": analysis["T"],
        "Guanine (G)": analysis["G"],
        "Cytosine (C)": analysis["C"],
        "Unknown (N)": analysis["N"]
    })

    col1, col2 = st.columns(2)

    with col1:
        st.metric("Sequence Length", analysis["Length"])

    with col2:
        st.metric("GC Content", f'{analysis["GC Content (%)"]}%')

    st.metric("AT Content", f'{analysis["AT Content (%)"]}%')

    st.subheader("5. Nucleotide Composition Chart")

    bases = ["A", "T", "G", "C", "N"]
    values = [analysis[base] for base in bases]

    fig, ax = plt.subplots()
    ax.bar(bases, values)
    ax.set_xlabel("Nucleotide")
    ax.set_ylabel("Count")
    ax.set_title("Nucleotide Composition")
    st.pyplot(fig)
    plt.close(fig)

    st.subheader("6. DNA Sequence Operations")

    st.write("**Original DNA Sequence**")
    st.code(dna)

    st.write("**Complement Sequence**")
    st.code(complement(dna))

    st.write("**Reverse Complement**")
    st.code(complement(dna)[::-1])

    st.write("**RNA Transcription**")
    st.code(transcribe(dna))

    st.write("**Protein Translation (Frame 1)**")
    st.code(translate(dna))

    st.subheader("7. Start and Stop Codons")

    start_positions = [
        i for i in range(len(dna) - 2)
        if dna[i:i+3] == "ATG"
    ]

    stop_positions = [
        i for i in range(len(dna) - 2)
        if dna[i:i+3] in ["TAA", "TAG", "TGA"]
    ]

    st.write("Start codon positions (ATG):", start_positions)
    st.write("Stop codon positions:", stop_positions)

    st.subheader("8. Motif Search")

    motif = st.text_input(
        "Enter a DNA motif to search (e.g. ATG)"
    ).upper().strip()

    if motif:
        if not re.fullmatch(r"[ACGTN]+", motif):
            st.error("Enter a valid DNA motif using A, T, G, C or N.")
        else:
            positions = [
                match.start()
                for match in re.finditer(
                    f"(?={re.escape(motif)})", dna
                )
            ]

            st.write("Motif:", motif)
            st.write("Occurrences:", len(positions))
            st.write("Positions (0-based):", positions)

    st.subheader("9. Sequence Comparison")

    if len(sequences) >= 2:

        ids = [item["Identifier"] for item in sequences]

        first_id = st.selectbox(
            "First sequence",
            ids,
            key="first"
        )

        second_id = st.selectbox(
            "Second sequence",
            ids,
            index=1,
            key="second"
        )

        first_seq = next(
            item["Sequence"] for item in sequences
            if item["Identifier"] == first_id
        )

        second_seq = next(
            item["Sequence"] for item in sequences
            if item["Identifier"] == second_id
        )

        similarity = SequenceMatcher(
            None, first_seq, second_seq
        ).ratio() * 100

        st.metric(
            "Sequence Similarity (approximate)",
            f"{similarity:.2f}%"
        )

    else:
        st.info("Upload at least two sequences to compare them.")

    st.subheader("10. GC Content Comparison")

    fig, ax = plt.subplots()

    ax.bar(
        df["Identifier"],
        df["GC Content (%)"]
    )

    ax.set_ylabel("GC Content (%)")
    ax.set_title("GC Content Comparison")
    ax.tick_params(axis="x", rotation=45)

    st.pyplot(fig)
    plt.close(fig)

    st.subheader("11. AT Content Comparison")

    fig, ax = plt.subplots()

    ax.bar(
        df["Identifier"],
        df["AT Content (%)"]
    )

    ax.set_ylabel("AT Content (%)")
    ax.set_title("AT Content Comparison")
    ax.tick_params(axis="x", rotation=45)

    st.pyplot(fig)
    plt.close(fig)

    st.subheader("12. Sequence Length Distribution")

    fig, ax = plt.subplots()

    ax.bar(
        df["Identifier"],
        df["Length"]
    )

    ax.set_ylabel("Sequence Length")
    ax.set_title("Sequence Length Distribution")
    ax.tick_params(axis="x", rotation=45)

    st.pyplot(fig)
    plt.close(fig)

    st.subheader("13. Export Results")

    csv_data = df.to_csv(index=False).encode("utf-8")

    st.download_button(
        "Download Analysis Results (CSV)",
        data=csv_data,
        file_name="FASTA_Analysis_Results.csv",
        mime="text/csv"
    )

    report = f"FASTA ANALYSIS REPORT\n\n"
    report += f"File: {uploaded_file.name}\n"
    report += f"Total Sequences: {len(sequences)}\n\n"

    for item in sequences:
        result = analyze_sequence(item["Sequence"])

        report += f"Identifier: {item['Identifier']}\n"
        report += f"Description: {item['Description']}\n"
        report += f"Sequence: {item['Sequence']}\n"
        report += f"Length: {result['Length']}\n"
        report += f"GC Content: {result['GC Content (%)']}%\n"
        report += f"AT Content: {result['AT Content (%)']}%\n"
        report += f"Complement: {complement(item['Sequence'])}\n"
        report += f"Reverse Complement: {complement(item['Sequence'])[::-1]}\n"
        report += f"RNA: {transcribe(item['Sequence'])}\n"
        report += f"Protein: {translate(item['Sequence'])}\n"
        report += "-" * 40 + "\n"

    st.download_button(
        "Download Text Report",
        data=report,
        file_name="FASTA_Analysis_Report.txt",
        mime="text/plain"
    )

else:
    st.info("Please upload a FASTA file to begin analysis.")

    st.markdown("""
    ### Project Features
    - FASTA file parsing
    - DNA sequence validation
    - Nucleotide composition
    - GC and AT content
    - Complement and reverse complement
    - DNA to RNA transcription
    - DNA to protein translation
    - Start and stop codon identification
    - Motif searching
    - Sequence comparison
    - Graphical visualizations
    - CSV and text report exports
    """)
