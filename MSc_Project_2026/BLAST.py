import argparse
import re
import subprocess
import tempfile
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import pandas as pd


IUPAC_COMPLEMENTS = {
	"A": "T",
	"T": "A",
	"C": "G",
	"G": "C",
	"U": "A",
	"R": "Y",
	"Y": "R",
	"S": "S",
	"W": "W",
	"K": "M",
	"M": "K",
	"B": "V",
	"D": "H",
	"H": "D",
	"V": "B",
	"N": "N",
	"-": "N",
}


def FastaToDict(input_file):
	fastadict = {}
	active_sequence_name = None

	with open(input_file) as file_one:
		for raw_line in file_one:
			line = raw_line.strip()
			if not line:
				continue
			if line.startswith(">"):
				active_sequence_name = line[1:]
				fastadict.setdefault(active_sequence_name, "")
				continue
			if active_sequence_name is None:
				raise ValueError(f"Invalid FASTA file without header: {input_file}")

			# If Uracil Present, Substitute for T (i.e. stick with DNA alphabet)
			fastadict[active_sequence_name] += re.sub("U", "T", line.upper())

	return fastadict


def make_safe_file_label(label):
	return re.sub(r"[^A-Za-z0-9._-]+", "_", str(label).strip()).strip("._-")


def get_db_output_dir(base_output_dir, db_name):
	db_label = make_safe_file_label(Path(db_name).name)
	return Path(base_output_dir) / db_label


def getComplement(seq, reverse=False, rule="N2N"):
	seq_comp = ""

	for base in seq.upper():
		if base == "N" and rule == "N2-":
			seq_comp += "-"
		else:
			seq_comp += IUPAC_COMPLEMENTS.get(base, "N")

	if reverse:
		return seq_comp[::-1]
	return seq_comp


def SSIdentification(SeqOne, SeqTwo, ReverseOrientation, FixedBack=False, threshold=4):
	# threshold is retained for compatibility with older callers.
	_ = threshold

	nuc_dict = {
		"A": "T",
		"T": "A",
		"C": "G",
		"G": "C",
	}

	max_binding_sites = 0
	max_binding_string = ""
	max_binding_percentage = 0

	hard_fail = False
	hard_fail_string = ""

	max_length = len(SeqOne) + len(SeqTwo) - 1

	seq_one_norm = SeqOne + " " * (max_length - len(SeqOne))
	seq_two_norm = SeqTwo + " " * (max_length - len(SeqTwo))
	seq_two_reversed = SeqTwo[::-1] + " " * (max_length - len(SeqTwo))

	if ReverseOrientation:
		combos_to_check = [
			(seq_two_norm, seq_one_norm),
			(seq_one_norm, seq_two_norm),
			(seq_one_norm, seq_two_reversed),
			(seq_two_reversed, seq_one_norm),
		]
	else:
		combos_to_check = [
			(seq_two_norm, seq_one_norm),
			(seq_one_norm, seq_two_norm),
		]

	for var_pair in combos_to_check:
		for i in range(var_pair[0].count(" ") + 1):
			if i == 0:
				dynamic_seq = var_pair[0]
			else:
				dynamic_seq = " " * i + var_pair[0][:-i]

			dynamic_seq_list = list(dynamic_seq)
			fixed_seq_list = list(var_pair[1])

			possible_binding_string = ""
			for string_pos in range(len(dynamic_seq_list)):
				if dynamic_seq_list[string_pos] in nuc_dict:
					if nuc_dict[dynamic_seq_list[string_pos]] == fixed_seq_list[string_pos]:
						possible_binding_string += "|"
					else:
						possible_binding_string += "-"
				else:
					possible_binding_string += "-"

			number_of_binding_matches = possible_binding_string.count("|")
			complete_binding_string = (
				dynamic_seq + "\n" + possible_binding_string + "\n" + var_pair[1]
			)

			if var_pair[1] == seq_one_norm:
				five_index = 0
				three_index = len(SeqOne)
			else:
				five_index = i
				three_index = i + len(SeqOne)

			upper_limit = five_index + 22
			lower_limit = max(three_index - 22, 0)

			five_prime_counts = possible_binding_string[five_index:upper_limit]
			three_prime_counts = possible_binding_string[lower_limit:three_index]

			weightings = [3, 2, 1.5]
			three_prime_loc = [-1, -2, -3]
			five_prime_loc = [0, 1, 2]

			original_score = [five_prime_counts, three_prime_counts]
			index_locations = [five_prime_loc, three_prime_loc]

			adjusted_weights = []
			for ib in [0, 1]:
				temp_score = original_score[ib].count("|") - original_score[ib].count("-")
				indexes = index_locations[ib]
				for iz in zip(indexes, weightings):
					if original_score[ib][iz[0]] == "|":
						temp_score += iz[1] - 1
				adjusted_weights.append(temp_score)

			if max(adjusted_weights) >= 21.5:
				hard_fail = True
				hard_fail_string = complete_binding_string

			if max_binding_sites < number_of_binding_matches:
				max_binding_sites = number_of_binding_matches
				max_binding_string = complete_binding_string

				if FixedBack is False:
					denom = min([len(SeqOne), len(SeqTwo)])
				else:
					denom = len(SeqOne)

				max_binding_percentage = (max_binding_sites / denom) * 100

	return (max_binding_percentage, max_binding_string, hard_fail, hard_fail_string)


@dataclass
class AllParameter:
	BlastnPath: str
	SamtoolsPath: str
	BlastnDBName: str
	PrimerName: str
	BackgroundCheck: str
	PrimerBlastnOutput: str
	BackgroundSearchSensitivity: str
	Evalue: str

	@classmethod
	def defaults(cls, script_dir):
		default_db = Path(script_dir) / "Databases" / "SmMIT" / "SmMIT"
		return cls(
			BlastnPath="blastn",
			SamtoolsPath="samtools",
			BlastnDBName=str(default_db),
			PrimerName="SmMIT_Forward",
			BackgroundCheck=str(default_db.with_suffix(".fna")),
			PrimerBlastnOutput=str(Path(script_dir) / "outputs"),
			BackgroundSearchSensitivity="Advanced",
			Evalue="10",
		)


def build_blastn_command(params, query_path, output_path, word_size, penalty):
	return [
		params.BlastnPath,
		"-word_size",
		word_size,
		"-gapopen",
		"5",
		"-gapextend",
		"2",
		"-reward",
		"1",
		"-penalty",
		penalty,
		"-evalue",
		str(params.Evalue),
		"-query",
		str(query_path),
		"-db",
		str(params.BlastnDBName),
		"-out",
		str(output_path),
		"-outfmt",
		"10 sseqid pident qstart qend sstart send evalue gaps sstrand",
	]


def build_samtools_command(params, fasta_path, clean_ref_id, lower_extension, upper_extension, adv_fasta_path, reverse=False):
	command = [params.SamtoolsPath, "faidx"]
	if reverse:
		command.append("-i")
	command.extend(
		[
			str(params.BackgroundCheck),
			f"{clean_ref_id}:{lower_extension}-{upper_extension}",
			"-o",
			str(fasta_path / adv_fasta_path.name),
		]
	)
	return command


def read_primer_sequence(primer_path):
	fasta = FastaToDict(str(primer_path))
	if not fasta:
		raise ValueError(f"No sequences found in primer FASTA: {primer_path}")
	return list(fasta.values())[0]


def BlastnBackgroundCheck(seq, AllParameter):
	max_background_score_binding_score = 0
	max_score_back_seq = ""
	hard_fail_boolean = False

	db_output_dir = get_db_output_dir(AllParameter.PrimerBlastnOutput, AllParameter.BlastnDBName)
	final_output_dir = db_output_dir / "final"
	temp_output_dir = db_output_dir / "tmp"
	final_output_dir.mkdir(parents=True, exist_ok=True)
	temp_output_dir.mkdir(parents=True, exist_ok=True)

	file_id = "{}_{}".format(
		make_safe_file_label(AllParameter.PrimerName),
		make_safe_file_label(AllParameter.BackgroundSearchSensitivity),
	)

	if AllParameter.BackgroundSearchSensitivity == "Advanced":
		penalty = "-1"
		word_size = "4"
	elif AllParameter.BackgroundSearchSensitivity == "Fast":
		penalty = "-3"
		word_size = "7"
	elif AllParameter.BackgroundSearchSensitivity == "Very Advanced":
		penalty = "-1"
		word_size = "3"
	else:
		penalty = "-2"
		word_size = "4"

	final_output_path = final_output_dir / f"{file_id}_Blastn_Output.csv"

	with tempfile.TemporaryDirectory(dir=temp_output_dir) as run_temp_dir:
		run_temp_dir_path = Path(run_temp_dir)
		input_filename = run_temp_dir_path / f"{file_id}_Blastn_Input.fa"
		raw_output_filename = run_temp_dir_path / f"{file_id}_Blastn_Raw.csv"

		with open(input_filename, "w") as tempfastainput:
			tempfastainput.write(f">Temp_Blastn_Fasta\n{seq}\n")

		blastn_command = build_blastn_command(
			AllParameter,
			input_filename,
			raw_output_filename,
			word_size,
			penalty,
		)
		print("BLAST command:", " ".join(blastn_command))

		blastn_run = subprocess.run(
			blastn_command,
			stdout=subprocess.PIPE,
			stderr=subprocess.PIPE,
			text=True,
		)

		if blastn_run.returncode != 0:
			raise RuntimeError(
				"BLASTn failed (exit code {}):\n{}\nCommand: {}".format(
					blastn_run.returncode,
					blastn_run.stderr.strip(),
					" ".join(blastn_command),
				)
			)

		try:
			blastnoutdf = pd.read_csv(raw_output_filename, header=None)
		except pd.errors.EmptyDataError:
			empty_df = pd.DataFrame(
				columns=[
					"Background_SeqID",
					"Percentage Identity",
					"qStart",
					"qEnd",
					"BackSeq_Start",
					"BackSeq_End",
					"Evalue",
					"Number Of Gaps",
					"Strand",
					"Cross Reactivity Score",
					"Advanced Cross Reactivity Percentage",
					"Advanced Cross Reactivity Percentage String",
					"Cross Reactivity Hard Fail",
					"Cross Reactivity Hard Fail String",
				]
			)
			empty_df.to_csv(final_output_path, index=None)
			return (0, "", False)

		blastnoutdf.columns = [
			"Background_SeqID",
			"Percentage Identity",
			"qStart",
			"qEnd",
			"BackSeq_Start",
			"BackSeq_End",
			"Evalue",
			"Number Of Gaps",
			"Strand",
		]
		blastnoutdf["Cross Reactivity Score"] = (
			(((blastnoutdf["qEnd"] + 1) - blastnoutdf["qStart"]) * (blastnoutdf["Percentage Identity"] / 100))
			/ len(seq)
		) * 100
		blastnoutdf["Advanced Cross Reactivity Percentage"] = pd.Series(index=blastnoutdf.index, dtype="float64")
		blastnoutdf["Advanced Cross Reactivity Percentage String"] = pd.Series(index=blastnoutdf.index, dtype="object")
		blastnoutdf["Cross Reactivity Hard Fail"] = False
		blastnoutdf["Cross Reactivity Hard Fail String"] = pd.Series(index=blastnoutdf.index, dtype="object")
		blastnoutdf["Processing Note"] = pd.Series(index=blastnoutdf.index, dtype="object")
		blastnoutdf = blastnoutdf.sort_values(by=["Cross Reactivity Score"], ascending=False)

		for blastoutindex in blastnoutdf.index.tolist():
			shorter_background = False
			reference_id = blastnoutdf.loc[blastoutindex, "Background_SeqID"]
			if reference_id.count("|") == 2:
				clean_ref_id = reference_id[reference_id.find("|") + 1 : -1]
			else:
				clean_ref_id = reference_id

			if blastnoutdf.loc[blastoutindex, "Strand"] == "plus":
				upper_extension = (
					(len(seq) - blastnoutdf.loc[blastoutindex, "qEnd"])
					+ blastnoutdf.loc[blastoutindex, "BackSeq_End"]
				)
				lower_extension = (
					blastnoutdf.loc[blastoutindex, "BackSeq_Start"]
					- blastnoutdf.loc[blastoutindex, "qStart"]
					+ 1
				)
				if lower_extension < 0:
					lower_extension = 0
					shorter_background = True

				adv_fasta_path = run_temp_dir_path / f"{make_safe_file_label(clean_ref_id)}_plus.fa"
				samtools_command = build_samtools_command(
					AllParameter,
					run_temp_dir_path,
					clean_ref_id,
					lower_extension,
					upper_extension,
					adv_fasta_path,
				)
			else:
				upper_extension = (
					blastnoutdf.loc[blastoutindex, "BackSeq_Start"]
					+ blastnoutdf.loc[blastoutindex, "qStart"]
					- 1
				)
				lower_extension = (
					blastnoutdf.loc[blastoutindex, "BackSeq_End"]
					- (len(seq) - blastnoutdf.loc[blastoutindex, "qEnd"])
				)
				if lower_extension < 0:
					lower_extension = 0
					shorter_background = True

				adv_fasta_path = run_temp_dir_path / f"{make_safe_file_label(clean_ref_id)}_minus.fa"
				samtools_command = build_samtools_command(
					AllParameter,
					run_temp_dir_path,
					clean_ref_id,
					lower_extension,
					upper_extension,
					adv_fasta_path,
					reverse=True,
				)

			samtools_run = subprocess.run(
				samtools_command,
				stdout=subprocess.DEVNULL,
				stderr=subprocess.PIPE,
				text=True,
			)
			if samtools_run.returncode != 0:
				blastnoutdf.loc[blastoutindex, "Processing Note"] = (
					"samtools faidx failed: {}".format(samtools_run.stderr.strip())
				)
				continue

			if not adv_fasta_path.exists():
				blastnoutdf.loc[blastoutindex, "Processing Note"] = (
					f"Expected samtools output was not created: {adv_fasta_path.name}"
				)
				continue

			fastadict = FastaToDict(adv_fasta_path)
			if not fastadict:
				blastnoutdf.loc[blastoutindex, "Processing Note"] = (
					f"samtools output fasta was empty: {adv_fasta_path.name}"
				)
				continue

			extra_seq = list(fastadict.values())[0]
			complement_seq = getComplement(extra_seq)

			if len(complement_seq) != len(seq):
				blastnoutdf.loc[blastoutindex, "Processing Note"] = (
					f"Skipped advanced check due to length mismatch ({len(complement_seq)} vs {len(seq)})"
				)
				continue

			background_max_binding_percentage, background_max_binding_string, background_hard_fail, background_string = SSIdentification(
				seq, complement_seq, False, shorter_background
			)

			blastnoutdf.loc[blastoutindex, "Advanced Cross Reactivity Percentage"] = background_max_binding_percentage
			blastnoutdf.loc[blastoutindex, "Advanced Cross Reactivity Percentage String"] = background_max_binding_string
			blastnoutdf.loc[blastoutindex, "Cross Reactivity Hard Fail"] = background_hard_fail
			blastnoutdf.loc[blastoutindex, "Cross Reactivity Hard Fail String"] = background_string

		blastnoutdf = blastnoutdf.sort_values(
			by=["Advanced Cross Reactivity Percentage", "Cross Reactivity Score"],
			ascending=False,
			na_position="last",
		)
		blastnoutdf.to_csv(final_output_path, index=None)

		processed_df = blastnoutdf.dropna(subset=["Advanced Cross Reactivity Percentage"])
		if not processed_df.empty:
			index_of_interest = processed_df.index.tolist()[0]
			maximum_percentage_match = processed_df.loc[index_of_interest, "Advanced Cross Reactivity Percentage"]
			max_homology_background_seq = processed_df.loc[index_of_interest, "Background_SeqID"]
			hard_fail_boolean = bool(processed_df["Cross Reactivity Hard Fail"].fillna(False).any())
		else:
			maximum_percentage_match = 0
			max_homology_background_seq = ""

		if maximum_percentage_match > max_background_score_binding_score:
			max_background_score_binding_score = maximum_percentage_match
			max_score_back_seq = max_homology_background_seq

	return (max_background_score_binding_score, max_score_back_seq, hard_fail_boolean)


def parse_args():
	script_dir = Path(__file__).resolve().parent
	defaults = AllParameter.defaults(script_dir)

	parser = argparse.ArgumentParser(description="Run BLASTn background checks for a primer FASTA.")
	parser.add_argument(
		"--primer",
		default=str(script_dir / "Sequences" / "SmMIT_Forward.txt"),
		help="Path to the primer FASTA/text file.",
	)
	parser.add_argument(
		"--db",
		default=defaults.BlastnDBName,
		help="Path to the BLAST database prefix (without extension).",
	)
	parser.add_argument(
		"--background",
		default=defaults.BackgroundCheck,
		help="Path to the background FASTA used by samtools faidx.",
	)
	parser.add_argument(
		"--sensitivity",
		default=defaults.BackgroundSearchSensitivity,
		choices=["Fast", "Standard", "Advanced", "Very Advanced"],
		help="BLAST search sensitivity preset.",
	)
	parser.add_argument(
		"--evalue",
		default=defaults.Evalue,
		help="BLAST E-value threshold.",
	)
	parser.add_argument(
		"--output-dir",
		default=defaults.PrimerBlastnOutput,
		help="Base output directory. Final outputs go into outputs/<db>/final and temp files into outputs/<db>/tmp.",
	)
	parser.add_argument(
		"--blastn-path",
		default=defaults.BlastnPath,
		help="Path to the blastn executable.",
	)
	parser.add_argument(
		"--samtools-path",
		default=defaults.SamtoolsPath,
		help="Path to the samtools executable.",
	)
	return parser.parse_args()


def main():
	args = parse_args()
	primer_input = Path(args.primer).resolve()

	params = AllParameter(
		BlastnPath=args.blastn_path,
		SamtoolsPath=args.samtools_path,
		BlastnDBName=str(Path(args.db).resolve()),
		PrimerName=primer_input.stem,
		BackgroundCheck=str(Path(args.background).resolve()),
		PrimerBlastnOutput=str(Path(args.output_dir).resolve()),
		BackgroundSearchSensitivity=args.sensitivity,
		Evalue=str(args.evalue),
	)

	query_sequence = read_primer_sequence(primer_input)
	complement = getComplement(query_sequence)
	ss_check = SSIdentification(query_sequence, complement, True)

	start = datetime.now()
	print("Primer:", primer_input)
	print("Sequence:", query_sequence)
	print("Self-binding check:", ss_check)
	print("Starting BLASTn Background Check at:", start.strftime("%Y-%m-%d %H:%M:%S"))
	blast_result = BlastnBackgroundCheck(query_sequence, params)
	end = datetime.now()

	final_output_path = (
		get_db_output_dir(params.PrimerBlastnOutput, params.BlastnDBName)
		/ "final"
		/ f"{make_safe_file_label(params.PrimerName)}_{make_safe_file_label(params.BackgroundSearchSensitivity)}_Blastn_Output.csv"
	)

	print("BLAST result:", blast_result)
	print("Final output:", final_output_path)
	print("Process completed at:", end.strftime("%Y-%m-%d %H:%M:%S"))


if __name__ == "__main__":
	main()
