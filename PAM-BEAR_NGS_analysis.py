import os
import subprocess
import sys
import gzip
import re
import threading
import matplotlib
from tkinter import StringVar, Radiobutton

matplotlib.use('Agg')  # Set before importing pyplot
from matplotlib import pyplot as plt
from collections import defaultdict
import pandas as pd
from tkinter import (
    Tk, Frame, Button, Label, Entry, filedialog, Scrollbar, Text,
    LabelFrame, messagebox, Checkbutton, ttk, BooleanVar
)
from tkinter.ttk import Progressbar
from Bio import SeqIO
from Bio.Seq import Seq
import logomaker

VENV_DIR = os.path.join(os.path.dirname(__file__), ".venv")
REQUIREMENTS = os.path.join(os.path.dirname(__file__), "requirements.txt")


# ---------------------------- Virtual Environment Initialization ----------------------------
def create_venv():
    if not os.path.exists(VENV_DIR):
        print("Creating virtual environment...")
        subprocess.run([sys.executable, "-m", "venv", VENV_DIR], check=True)

    pip_exec = os.path.join(VENV_DIR, "Scripts" if os.name == "nt" else "bin", "pip")

    print("Upgrading pip...")
    subprocess.run([sys.executable, "-m", "pip", "install", "--upgrade", "pip"], check=True)

    if not os.path.exists(REQUIREMENTS):
        raise FileNotFoundError(f"requirements.txt not found in {os.path.dirname(__file__)}")

    print("Installing dependencies...")
    subprocess.run(
        [pip_exec, "install", "-r", REQUIREMENTS, "-i", "https://pypi.tuna.tsinghua.edu.cn/simple"],
        check=True
    )


# ---------------------------- Core Business Logic ----------------------------
def reverse_complement_fasta(input_path, output_path):
    """Generate a reverse complement FASTA file"""
    try:
        with open(output_path, 'w') as out_f:
            for record in SeqIO.parse(input_path, "fasta"):
                rc_seq = str(Seq(record.seq).reverse_complement())
                out_f.write(f">{record.id}_reverse_complement\n{rc_seq}\n")
        return True
    except Exception as e:
        raise RuntimeError(f"Failed to generate reverse complement sequences: {str(e)}")


def read_fastq(fastq_path):
    """Read a FastQ file and return sequences and quality values"""
    records = []
    if fastq_path.endswith('.gz'):
        # For gzip files, open in binary mode and then decode
        with gzip.open(fastq_path, 'rb') as f:
            content = f.read().decode('utf-8')
            lines = content.splitlines()
            i = 0
            while i < len(lines):
                if lines[i].startswith('@'):
                    header = lines[i]
                    seq = lines[i+1] if i+1 < len(lines) else ''
                    qual = lines[i+3] if i+3 < len(lines) else ''
                    records.append((header, seq, qual))
                    i += 4
                else:
                    i += 1
    else:
        # For plain text files, specify UTF-8 encoding
        with open(fastq_path, 'r', encoding='utf-8') as f:
            while True:
                header = f.readline().strip()
                if not header:
                    break
                seq = f.readline().strip()
                f.readline()  # Skip the "+" line
                qual = f.readline().strip()  # Read quality values
                records.append((header, seq, qual))
    return records


def read_fasta(fasta_path):
    """Read a FASTA file and return sequences"""
    sequences = []
    if fasta_path.endswith('.gz'):
        # For gzip files, open in binary mode and then decode
        with gzip.open(fasta_path, 'rb') as f:
            content = f.read().decode('utf-8')
            from io import StringIO
            from Bio import SeqIO
            fasta_io = StringIO(content)
            for record in SeqIO.parse(fasta_io, "fasta"):
                sequences.append(str(record.seq))
    else:
        # For plain text files, specify UTF-8 encoding
        with open(fasta_path, 'r', encoding='utf-8') as f:
            for record in SeqIO.parse(f, "fasta"):
                sequences.append(str(record.seq))
    return sequences


def pair_and_merge_sequences(up_records, down_records, reverse_complement_downstream=True):
    """Pair upstream and downstream sequences and merge them"""
    merged_records = []
    unpaired_count = 0

    # Add detailed length checks and logging
    if not up_records:
        raise ValueError("Upstream sequence records are empty")
    if not down_records:
        raise ValueError("Downstream sequence records are empty")

    # Check lengths in advance; raise an error directly on mismatch
    if len(up_records) != len(down_records):
        raise ValueError(f"Upstream sequence count ({len(up_records)}) does not match downstream sequence count ({len(down_records)})")

    for i, (up_header, up_seq, up_qual) in enumerate(up_records):
        # Double-check index validity
        if i >= len(down_records):
            unpaired_count += 1
            continue
        # Re-confirm that down_records[i] is accessible
        if i >= len(down_records):
            continue  # Extra safeguard
        try:
            down_header, down_seq, down_qual = down_records[i]
        except IndexError as e:
            unpaired_count += 1
            continue

        # Validate ID matching (handle common /1 and /2 identifiers)
        up_id = up_header.split()[0].replace('/1', '').replace('_R1', '')
        down_id = down_header.split()[0].replace('/2', '').replace('_R2', '')
        if up_id != down_id:
            unpaired_count += 1
            continue

        # Reverse complement processing for the downstream sequence
        if reverse_complement_downstream:
            down_seq = str(Seq(down_seq).reverse_complement())
            down_qual = down_qual[::-1]  # Reverse quality values in sync

        # Compute the overlap between the end of the upstream sequence and the start of the downstream sequence, and deduplicate
        overlap_len = get_max_overlap(up_seq, down_seq)
        # Merge sequences (upstream + downstream with the overlap removed)
        merged_seq = up_seq + down_seq[overlap_len:]  # Remove the downstream overlap
        # Merge quality values (upstream quality + downstream quality with the overlap removed)
        merged_qual = up_qual + down_qual[overlap_len:]

        merged_header = f"{up_header}_merged|overlap_removed={overlap_len}"
        merged_records.append((merged_header, merged_seq, merged_qual))

    return merged_records, unpaired_count


def get_max_overlap(upstream, downstream):
    """Compute the maximum overlap length between the end of the upstream sequence and the start of the downstream sequence"""
    max_possible = min(len(upstream), len(downstream))  # Maximum possible overlap is the length of the shorter sequence
    for i in range(max_possible, 0, -1):
        # Check whether the last i bases of the upstream match the first i bases of the downstream (case-insensitive)
        if upstream[-i:].upper() == downstream[:i].upper():
            return i
    return 0  # No overlap


def find_flanking_regions(seq, upstream, downstream):
    """Match upstream and downstream sequences simultaneously and return a list of matched intervals (including the deduplicated full sequence).
    If downstream is empty, match only the upstream sequence plus all following bases as the variable region."""
    if not downstream:
        # Single-end mode: match only the upstream sequence and capture all following bases as the variable region
        pattern = re.compile(
            f"({re.escape(upstream)})(.+)",
            re.IGNORECASE
        )
        matches = []
        for match in pattern.finditer(seq):
            upstream_seq = match.group(1)
            var_seq = match.group(2)
            full_seq = upstream_seq + var_seq
            start = match.start(1)
            up_end = match.end(1)
            # No downstream data; fill in placeholder values
            matches.append((
                start,
                up_end,
                up_end,          # down_start_original placeholder
                up_end + len(var_seq),  # down_end_trimmed placeholder
                var_seq,
                full_seq,
                0                # overlap_len = 0
            ))
        return matches

    # Paired-end mode: match upstream and downstream sequences simultaneously
    pattern = re.compile(
        f"({re.escape(upstream)})(.*?)({re.escape(downstream)})",
        re.IGNORECASE
    )
    matches = []
    for match in pattern.finditer(seq):
        upstream_seq = match.group(1)  # Matched upstream sequence
        var_seq = match.group(2)  # Middle variable region
        downstream_seq = match.group(3)  # Matched downstream sequence

        # Compute the overlap length between upstream and downstream and remove duplicates
        overlap_len = get_max_overlap(upstream_seq, downstream_seq)
        downstream_trimmed = downstream_seq[overlap_len:]  # Remove the downstream overlap

        # Generate the deduplicated full sequence (upstream + variable region + deduplicated downstream)
        full_seq = upstream_seq + var_seq + downstream_trimmed

        # Record position information (adjust the downstream end position because the overlap was removed)
        start = match.start(1)
        up_end = match.end(1)
        down_start_original = match.start(3)
        down_end_trimmed = down_start_original + len(downstream_trimmed)  # Corrected downstream end position

        matches.append((
            start,
            up_end,
            down_start_original,
            down_end_trimmed,
            var_seq,
            full_seq,  # Deduplicated full sequence
            overlap_len  # Overlap length, for logging
        ))
    return matches


def filter_variable_regions(matches, min_len, max_len):
    """Filter valid regions by length (adapted to the new match result format)"""
    valid_regions = []
    for (start, up_end, down_start, down_end_trimmed, var_seq, full_seq, overlap_len) in matches:
        var_len = len(var_seq)  # Variable region length
        if min_len <= var_len <= max_len:
            valid_regions.append((
                start,
                up_end,
                down_start,
                down_end_trimmed,
                var_seq,
                full_seq,  # Keep the deduplicated full sequence
                var_len,
                overlap_len  # Keep the overlap length
            ))
    return valid_regions


def save_filtered_fasta(regions, output_path, reverse_complement=False, min_reads=1):
    """Save sequences meeting the length requirements (save only variable region sequences)"""
    from collections import Counter

    # Count occurrences of each sequence
    sequence_counter = Counter(region[4] for region in regions)  # region[4] is var_seq

    # Filter out sequences with fewer than the minimum reads count
    filtered_sequences = {seq: count for seq, count in sequence_counter.items() if count >= min_reads}

    with open(output_path, 'w') as f:
        seq_idx = 0
        for var_seq, count in filtered_sequences.items():
            # For each qualifying sequence, write it repeatedly according to its occurrence count
            for i in range(count):
                # Output only the variable region sequence (excluding upstream and downstream sequences)
                # Removed the total_reads field to avoid sequence source conflict errors when uploading to WebLogo
                header = f">unique_seq_{seq_idx}_occurrence_{i+1}"
                f.write(f"{header}\n{var_seq}\n")

                # If a reverse complement sequence is needed (based on the variable region sequence)
                if reverse_complement:
                    rc_seq = str(Seq(var_seq).reverse_complement())
                    f.write(f"{header}_reverse_complement\n{rc_seq}\n")
            seq_idx += 1


def save_sequence_counts_to_csv(regions, output_csv_path, min_reads=1):
    """Save sequence count statistics to a CSV file"""
    from collections import Counter
    import csv

    # Count occurrences of each sequence (using variable region sequences instead of full sequences)
    sequence_counter = Counter(region[4] for region in regions)  # Use the var_seq field (variable region)
    total_reads = sum(sequence_counter.values())

    # Sort by count from high to low and filter out sequences with fewer than the minimum reads count
    sorted_sequences = [(seq, count) for seq, count in sequence_counter.most_common() if count >= min_reads]

    # Write to the CSV file
    with open(output_csv_path, 'w', newline='', encoding='utf-8') as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(['Sequence', 'Reads', 'Percentage'])
        for sequence, count in sorted_sequences:
            percentage = (count / total_reads) * 100 if total_reads > 0 else 0
            writer.writerow([sequence, count, f"{percentage:.2f}%"])


def generate_weblogo(fasta_path, output_png):
    """Generate a sequence logo"""
    try:
        sequences = []
        for rec in SeqIO.parse(fasta_path, "fasta"):
            seq = str(rec.seq).upper()
            seq = re.sub(r'[^ACGT]', 'A', seq)
            sequences.append(seq)

        if not sequences:
            raise ValueError("No valid sequences in the FASTA file")

        seq_length = len(sequences[0])
        for seq in sequences:
            if len(seq) != seq_length:
                raise ValueError("Sequence lengths are inconsistent; cannot generate the sequence logo")

        counts_matrix = logomaker.alignment_to_matrix(sequences)
        pwm_matrix = logomaker.transform_matrix(counts_matrix, from_type='counts', to_type='probability')

        plt.figure(figsize=(15, 4))
        logo = logomaker.Logo(pwm_matrix, color_scheme='classic', font_name='Arial')
        plt.title("Variable Region Sequence Logo")
        plt.ylabel("Probability")
        plt.savefig(output_png, dpi=300, bbox_inches='tight')
        plt.close()
    except Exception as e:
        raise RuntimeError(f"Failed to generate the sequence logo: {str(e)}")


# ---------------------------- GUI Interface ----------------------------
class NGSApp:
    def __init__(self, master):
        self.master = master
        master.title("NGS Dual-Target Sequence Analysis System")
        master.geometry("1050x950")

        # File type selection
        self.file_type = StringVar(value="fastq")

        # PAM orientation selection
        self.pam_orientation = StringVar(value="5'")

        self.create_input_widgets()
        self.create_output_widgets()
        self.create_status_area()

    def create_input_widgets(self):
        frame = LabelFrame(self.master, text="Input Parameters")
        frame.grid(row=0, column=0, padx=10, pady=10, sticky="nsew")

        # File type selection
        file_type_frame = Frame(frame)
        file_type_frame.grid(row=0, column=0, columnspan=3, sticky='w')
        Label(file_type_frame, text="Input File Type:").pack(side='left')
        Radiobutton(file_type_frame, text="FASTQ", variable=self.file_type, value="fastq").pack(side='left')
        Radiobutton(file_type_frame, text="FASTA", variable=self.file_type, value="fasta").pack(side='left')

        self.create_file_entries(frame)
        self.create_target_settings(frame)

    def create_file_entries(self, parent):
        # Upstream file input widgets
        self.input_label = Label(parent, text="Upstream File Path:")
        self.input_label.grid(row=1, column=0, sticky='w')
        self.input_entry = Entry(parent, width=70)
        self.input_entry.grid(row=1, column=1)
        self.browse_input_button = Button(parent, text="Browse", command=self.browse_input_file)
        self.browse_input_button.grid(row=1, column=2)

        # Downstream file input widgets (optional)
        self.downstream_file_label = Label(parent, text="Downstream File Path (Optional):")
        self.downstream_file_label.grid(row=2, column=0, sticky='w')
        self.downstream_input_entry = Entry(parent, width=70)
        self.downstream_input_entry.grid(row=2, column=1)
        self.browse_downstream_button = Button(parent, text="Browse", command=self.browse_downstream_file)
        self.browse_downstream_button.grid(row=2, column=2)

    def create_target_settings(self, parent):
        settings_frame = LabelFrame(parent, text="Target Sequence Settings")
        settings_frame.grid(row=3, column=0, columnspan=3, pady=5, sticky='ew')

        Label(settings_frame, text="Upstream Sequence:").grid(row=0, column=0)
        self.upstream_entry = Entry(settings_frame, width=25)
        self.upstream_entry.grid(row=0, column=1)

        Label(settings_frame, text="Downstream Sequence (Optional):").grid(row=0, column=2)
        self.downstream_entry = Entry(settings_frame, width=25)
        self.downstream_entry.grid(row=0, column=3)

        Label(settings_frame, text="Length Range:").grid(row=0, column=4)
        self.min_len_entry = Entry(settings_frame, width=5)
        self.min_len_entry.grid(row=0, column=5)
        Label(settings_frame, text="-").grid(row=0, column=6)
        self.max_len_entry = Entry(settings_frame, width=5)
        self.max_len_entry.grid(row=0, column=7)

        # Add a minimum reads filter
        Label(settings_frame, text="Min Reads:").grid(row=1, column=0)
        self.min_reads_entry = Entry(settings_frame, width=10)
        self.min_reads_entry.grid(row=1, column=1)
        self.min_reads_entry.insert(0, "50")  # Default value is 50

        # Add a PAM orientation selection
        Label(settings_frame, text="PAM Orientation:").grid(row=1, column=2)
        pam_frame = Frame(settings_frame)
        pam_frame.grid(row=1, column=3, sticky='w')
        Radiobutton(pam_frame, text="5'PAM", variable=self.pam_orientation, value="5'").pack(side='left')
        Radiobutton(pam_frame, text="3'PAM", variable=self.pam_orientation, value="3'").pack(side='left')

    def create_output_widgets(self):
        frame = LabelFrame(self.master, text="Output Settings")
        frame.grid(row=1, column=0, padx=10, pady=10, sticky="nsew")

        Label(frame, text="FASTA Path:").grid(row=0, column=0)
        self.fasta_entry = Entry(frame, width=70)
        self.fasta_entry.grid(row=0, column=1)
        Button(frame, text="Browse", command=lambda: self.browse_save_entry(self.fasta_entry, 'fasta')).grid(row=0,
                                                                                                             column=2)

        # Reverse complement option
        self.rc_var = BooleanVar()
        Checkbutton(
            frame,
            text="Generate Reverse Complement Sequences",
            variable=self.rc_var
        ).grid(row=0, column=3, padx=5)

        Label(frame, text="WebLogo Path:").grid(row=1, column=0)
        self.weblogo_entry = Entry(frame, width=70)
        self.weblogo_entry.grid(row=1, column=1)
        Button(frame, text="Browse", command=lambda: self.browse_save_entry(self.weblogo_entry, 'png')).grid(row=1,
                                                                                                             column=2)

        # CSV output path
        Label(frame, text="CSV Stats Path:").grid(row=2, column=0)
        self.csv_entry = Entry(frame, width=70)
        self.csv_entry.grid(row=2, column=1)
        Button(frame, text="Browse", command=lambda: self.browse_save_entry(self.csv_entry, 'csv')).grid(row=2,
                                                                                                         column=2)

    def create_status_area(self):
        frame = LabelFrame(self.master, text="Run Status")
        frame.grid(row=3, column=0, padx=10, pady=10, sticky="nsew")

        self.progress = Progressbar(frame, orient="horizontal", length=850, mode="determinate")
        self.progress.pack(pady=5)

        self.log_text = Text(frame, wrap="word", width=110, height=20)
        self.log_text.pack(side="left", fill="both")
        scroll = Scrollbar(frame, command=self.log_text.yview)
        scroll.pack(side="right", fill="y")
        self.log_text.config(yscrollcommand=scroll.set)

        btn_frame = Frame(frame)
        btn_frame.pack(pady=5)
        Button(btn_frame, text="Start Analysis", command=self.start_analysis).pack(side="left", padx=5)
        Button(btn_frame, text="Clear Log", command=self.clear_log).pack(side="left", padx=5)

    # ---------------------------- Event Handlers ----------------------------
    def browse_input_file(self):
        file_type = self.file_type.get()
        if file_type == "fastq":
            path = filedialog.askopenfilename(filetypes=[("FastQ Files", "*.fastq *.fq *.fastq.gz *.fq.gz")])
        else:
            path = filedialog.askopenfilename(filetypes=[("FASTA Files", "*.fasta *.fa *.fas *.fasta.gz *.fa.gz")])
        self.input_entry.delete(0, 'end')
        self.input_entry.insert(0, path)

    def browse_downstream_file(self):
        file_type = self.file_type.get()
        if file_type == "fastq":
            path = filedialog.askopenfilename(filetypes=[("FastQ Files", "*.fastq *.fq *.fastq.gz *.fq.gz")])
        else:
            path = filedialog.askopenfilename(filetypes=[("FASTA Files", "*.fasta *.fa *.fas *.fasta.gz *.fa.gz")])
        self.downstream_input_entry.delete(0, 'end')
        self.downstream_input_entry.insert(0, path)

    def browse_save_entry(self, entry, filetype):
        ext_map = {'fasta': [('FASTA Files', '*.fasta')], 'png': [('PNG Images', '*.png')], 'csv': [('CSV Files', '*.csv')]}
        path = filedialog.asksaveasfilename(defaultextension=f".{filetype}", filetypes=ext_map[filetype])
        entry.delete(0, 'end')
        entry.insert(0, path)

    def browse_directory(self, entry):
        path = filedialog.askdirectory()
        entry.delete(0, 'end')
        entry.insert(0, path)

    def clear_log(self):
        self.log_text.delete(1.0, "end")

    def validate_inputs(self):
        inputs = {
            'input_path': self.input_entry.get().strip(),
            'downstream_path': self.downstream_input_entry.get().strip(),
            'upstream': self.upstream_entry.get().strip(),
            'downstream': self.downstream_entry.get().strip(),
            'min_len': self.min_len_entry.get().strip(),
            'max_len': self.max_len_entry.get().strip(),
            'min_reads': self.min_reads_entry.get().strip(),  # Add the minimum reads parameter
            'fasta_path': self.fasta_entry.get().strip(),
            'weblogo_path': self.weblogo_entry.get().strip(),
            'csv_path': self.csv_entry.get().strip(),  # Add the CSV path
            'rc_var': self.rc_var.get(),
            'pam_orientation': self.pam_orientation.get()  # PAM orientation parameter
        }
        # Flag whether this is single-end mode (no downstream file or downstream target sequence)
        inputs['has_downstream'] = bool(inputs['downstream_path'] or inputs['downstream'])

        errors = []
        # Validate required input parameters
        if not inputs['input_path']:
            errors.append("Please enter the upstream file path")
        if not inputs['upstream']:
            errors.append("Please enter the upstream target sequence")
        # Downstream file path and downstream target sequence are now optional
        if not inputs['min_len'].isdigit() or not inputs['max_len'].isdigit():
            errors.append("Length range must be numeric")
        else:
            inputs['min_len'] = int(inputs['min_len'])
            inputs['max_len'] = int(inputs['max_len'])
            if inputs['min_len'] > inputs['max_len']:
                errors.append("Minimum length cannot be greater than maximum length")

        # Validate the minimum reads count
        if not inputs['min_reads'].isdigit():
            errors.append("Minimum reads count must be numeric")
        else:
            inputs['min_reads'] = int(inputs['min_reads'])
            if inputs['min_reads'] < 1:
                errors.append("Minimum reads count must be greater than 0")

        # Validate output paths
        if not inputs['fasta_path']:
            errors.append("Please enter the FASTA output path")

        if errors:
            messagebox.showerror("Input Error", "\n".join(errors))
            return None
        return inputs

    def process_sequences(self, params, file_type):
        """Unified function for processing FastQ and FASTA sequences"""
        try:
            self.progress["value"] = 10
            self.log_text.insert("end", f"Start reading the {file_type.upper()} file...\n")
            self.log_text.see("end")

            # Determine whether this is single-end mode (no downstream file)
            is_single_end = not params['downstream_path']

            # Read upstream and downstream sequences according to the file type
            if file_type == "fastq":
                up_records = read_fastq(params['input_path'])
                self.log_text.insert("end", f"Successfully read upstream sequences: {len(up_records)} records\n")
                self.log_text.see("end")

                if is_single_end:
                    # Single-end mode: use the upstream sequences directly, no pairing and merging needed
                    self.log_text.insert("end", "Single-end mode: skip sequence pairing and merging, analyze the upstream sequences directly...\n")
                    self.log_text.see("end")
                    self.progress["value"] = 30
                    valid_records = []
                    invalid_count = 0
                    pattern = re.compile(r'[^ACGT]', re.IGNORECASE)
                    for header, seq, qual in up_records:
                        if pattern.search(seq):
                            invalid_count += 1
                        else:
                            valid_records.append((header, seq, qual))
                else:
                    down_records = read_fastq(params['downstream_path'])
                    self.log_text.insert("end", f"Successfully read downstream sequences: {len(down_records)} records\n")
                    self.log_text.see("end")

                    # Pair and merge sequences
                    self.log_text.insert("end", "Start pairing and merging upstream and downstream sequences...\n")
                    self.log_text.see("end")
                    merged_records, unpaired = pair_and_merge_sequences(up_records, down_records)
                    self.log_text.insert("end", f"Successfully merged sequences: {len(merged_records)} records\n")
                    self.log_text.insert("end", f"Unpaired sequences: {unpaired} records\n")
                    self.log_text.see("end")
                    self.progress["value"] = 30

                    # Extract sequence data from merged_records
                    valid_records = []
                    invalid_count = 0
                    pattern = re.compile(r'[^ACGT]', re.IGNORECASE)
                    for header, seq, qual in merged_records:
                        if pattern.search(seq):
                            invalid_count += 1
                        else:
                            valid_records.append((header, seq, qual))
            else:  # FASTA
                up_seqs = read_fasta(params['input_path'])
                self.log_text.insert("end", f"Successfully read upstream sequences: {len(up_seqs)} records\n")
                self.log_text.see("end")

                if is_single_end:
                    # Single-end mode: use the upstream sequences directly
                    self.log_text.insert("end", "Single-end mode: skip sequence pairing and merging, analyze the upstream sequences directly...\n")
                    self.log_text.see("end")
                    self.progress["value"] = 30
                    valid_records = []
                    invalid_count = 0
                    pattern = re.compile(r'[^ACGT]', re.IGNORECASE)
                    for seq in up_seqs:
                        if pattern.search(seq):
                            invalid_count += 1
                        else:
                            valid_records.append(("upstream_seq", seq, "I"*len(seq)))
                else:
                    down_seqs = read_fasta(params['downstream_path'])
                    self.log_text.insert("end", f"Successfully read downstream sequences: {len(down_seqs)} records\n")
                    self.log_text.see("end")

                    if len(up_seqs) != len(down_seqs):
                        raise ValueError("Upstream sequence count does not match downstream sequence count")

                    # Pair and merge sequences (FASTA has no quality values; process sequences only)
                    merged_seqs = []
                    unpaired = 0
                    for i, (up_seq, down_seq) in enumerate(zip(up_seqs, down_seqs)):
                        # Simple ID matching (FASTA sequences are usually paired in order)
                        if i >= len(up_seqs) or i >= len(down_seqs):
                            unpaired += 1
                            continue
                        # Reverse complement the downstream sequence
                        rc_down_seq = str(Seq(down_seq).reverse_complement())
                        merged_seqs.append(up_seq + rc_down_seq)

                    self.log_text.insert("end", f"Successfully merged sequences: {len(merged_seqs)} records\n")
                    self.log_text.insert("end", f"Unpaired sequences: {unpaired} records\n")
                    self.log_text.see("end")
                    self.progress["value"] = 30

                    # Extract sequence data from merged_seqs
                    valid_records = []
                    invalid_count = 0
                    pattern = re.compile(r'[^ACGT]', re.IGNORECASE)
                    for seq in merged_seqs:
                        if pattern.search(seq):
                            invalid_count += 1
                        else:
                            # Create simulated (header, seq, qual) tuples for FASTA sequences
                            valid_records.append(("merged_seq", seq, "I"*len(seq)))  # Use default quality values

            self.log_text.insert("end", f"Removed sequences containing invalid characters: {invalid_count} records\n")
            self.log_text.insert("end", f"Remaining valid sequences: {len(valid_records)} records\n")
            self.log_text.see("end")
            self.progress["value"] = 40

            # Find variable regions
            total_regions = 0
            deleted_regions = 0
            invalid_reads = 0
            valid_regions = []
            region_counts = defaultdict(int)

            # Diagnostic logging: output the search patterns and sample sequences to help troubleshoot matching failures
            up_pat = re.compile(re.escape(params['upstream']), re.IGNORECASE)
            dn_pat = re.compile(re.escape(params['downstream']), re.IGNORECASE) if params['downstream'] else None
            self.log_text.insert("end", f"Upstream target sequence: {params['upstream']} (length={len(params['upstream'])})\n")
            if params['downstream']:
                self.log_text.insert("end", f"Downstream target sequence: {params['downstream']} (length={len(params['downstream'])})\n")
            else:
                self.log_text.insert("end", "Downstream target sequence: not provided (matching the upstream only)\n")
            self.log_text.insert("end", f"Length window: {params['min_len']}-{params['max_len']}\n")
            self.log_text.see("end")

            up_found_count = 0
            dn_found_count = 0
            both_found_count = 0

            for header, seq, _ in valid_records:
                matches = find_flanking_regions(seq, params['upstream'], params['downstream'])
                # Diagnostics: check whether the upstream and downstream are present in the sequence separately
                if up_pat.search(seq):
                    up_found_count += 1
                if dn_pat and dn_pat.search(seq):
                    dn_found_count += 1
                    if up_pat.search(seq):
                        both_found_count += 1
                total_regions += len(matches)
                filtered = filter_variable_regions(matches, params['min_len'], params['max_len'])
                deleted_regions += (len(matches) - len(filtered))
                if len(matches) > 0 and len(filtered) == 0:
                    invalid_reads += 1
                for region in filtered:
                    var_seq = region[4]
                    region_counts[var_seq] += 1
                    valid_regions.append(region)

            self.log_text.insert("end", f"--- Diagnostic Information ---\n")
            self.log_text.insert("end", f"Total valid sequences: {len(valid_records)}\n")
            self.log_text.insert("end", f"Reads containing the upstream target sequence: {up_found_count}\n")
            if dn_pat:
                self.log_text.insert("end", f"Reads containing the downstream target sequence: {dn_found_count}\n")
                self.log_text.insert("end", f"Reads containing both upstream and downstream target sequences: {both_found_count}\n")
            # Print the first 3 sample sequences
            sample_count = min(3, len(valid_records))
            for i in range(sample_count):
                s = valid_records[i][1]
                self.log_text.insert("end", f"Sample sequence[{i}]: {s[:80]}... (full length={len(s)}bp)\n")
            self.log_text.insert("end", f"--- End of Diagnostics ---\n")
            self.log_text.see("end")

            self.log_text.insert("end", f"Total variable regions found: {total_regions}\n")
            self.log_text.insert("end", f"Regions filtered out due to length: {deleted_regions}\n")
            self.log_text.insert("end", f"Completely invalid reads: {invalid_reads}\n")
            self.log_text.see("end")
            self.progress["value"] = 50

            # Filter regions by the minimum reads count
            filtered_regions_by_reads = [region for region in valid_regions
                                         if region_counts[region[4]] >= params['min_reads']]

            # Count unique sequences after filtering for log display
            filtered_sequences = {}
            for region in filtered_regions_by_reads:
                var_seq = region[4]
                if var_seq not in filtered_sequences:
                    filtered_sequences[var_seq] = 0
                filtered_sequences[var_seq] += 1

            self.log_text.insert("end", f"Remaining regions after filtering with a minimum of {params['min_reads']} reads: {len(filtered_regions_by_reads)}\n")
            self.log_text.insert("end", f"Unique sequences after deduplication: {len(set(region[4] for region in filtered_regions_by_reads))}\n")
            self.log_text.see("end")

            # Determine whether to reverse complement the variable regions based on the PAM orientation
            if params['pam_orientation'] == "3'":
                # For 3'PAM, reverse complement all variable region sequences
                processed_regions = []
                for region in filtered_regions_by_reads:
                    # region[4] is var_seq (variable region sequence)
                    rc_var_seq = str(Seq(region[4]).reverse_complement())
                    # Create a new region tuple with the variable region replaced by the reverse complement sequence
                    new_region = (region[0], region[1], region[2], region[3], rc_var_seq,
                                  str(Seq(region[5]).reverse_complement()), region[6], region[7])
                    processed_regions.append(new_region)
                filtered_regions_by_reads = processed_regions

            # Save the FASTA file
            save_filtered_fasta(filtered_regions_by_reads, params['fasta_path'], params['rc_var'], params['min_reads'])
            self.log_text.insert("end", f"Saved the filtered sequences to: {params['fasta_path']}\n")
            self.log_text.see("end")
            self.progress["value"] = 60

            # Save the CSV statistics file
            if params['csv_path']:
                save_sequence_counts_to_csv(filtered_regions_by_reads, params['csv_path'], params['min_reads'])
                self.log_text.insert("end", f"Saved the sequence statistics to: {params['csv_path']}\n")
                self.log_text.see("end")
            self.progress["value"] = 65

            # Generate the WebLogo
            if params['weblogo_path']:
                generate_weblogo(params['fasta_path'], params['weblogo_path'])
                self.log_text.insert("end", f"Generated the sequence logo at: {params['weblogo_path']}\n")
                self.log_text.see("end")
            self.progress["value"] = 70

            self.progress["value"] = 100
            self.log_text.insert("end", f"{file_type.upper()} analysis completed!\n")
            self.log_text.see("end")

        except Exception as e:
            self.log_text.insert("end", f"Error: {str(e)}\n")
            self.log_text.see("end")
        finally:
            self.progress.stop()

    def process_fastq(self, params):
        """Process a FastQ file"""
        self.process_sequences(params, "fastq")

    def process_fasta(self, params):
        """Process a FASTA file"""
        self.process_sequences(params, "fasta")

    def start_analysis(self):
        params = self.validate_inputs()
        if params:
            if self.file_type.get() == "fasta":
                threading.Thread(target=self.process_fasta, args=(params,)).start()
            else:
                threading.Thread(target=self.process_fastq, args=(params,)).start()


if __name__ == "__main__":
    try:
        # create_venv()  # Uncomment to create the virtual environment on first run
        root = Tk()
        app = NGSApp(root)
        root.mainloop()
    except Exception as e:
        print(f"Failed to start the program: {str(e)}")
        sys.exit(1)
