import os
from datetime import datetime
import sys
import re
import subprocess
import random
import pandas as pd
from pathlib import Path
import argparse

def FastaToDict(InputFile):
	fastadict = {}
	with open(InputFile) as file_one:
		for line in file_one:
			line = line.strip()
			if not line:
				continue
			if line.startswith(">"):
				active_sequence_name = line[1:]
				if active_sequence_name not in fastadict:
					fastadict[active_sequence_name] = ''
				continue
			sequence = line
			# If Uracil Present, Substitute for T (I.e. stick with 4 DNA bases)
			fastadict[active_sequence_name] += re.sub('U','T',sequence.upper())
	return fastadict

def make_safe_file_label(label):
	return re.sub(r'[^A-Za-z0-9._-]+', '_', str(label).strip()).strip('._-')


def get_db_output_dir(base_output_dir, db_prefix):
	db_name = os.path.basename(str(db_prefix).rstrip(os.sep))
	db_dir = os.path.dirname(str(db_prefix))
	if db_dir and os.path.abspath(db_dir) != os.path.abspath(base_output_dir):
		return db_dir
	return os.path.join(base_output_dir, make_safe_file_label(db_name))


# Function to obtain complement of sequence
def getComplement(seq,
				 reverse=False,
				 rule='N2N'):

	seqComp = ""
	for base in seq.upper():
		base = base.upper()
		if base == "A":
			seqComp += "T"
		elif base == "T":
			seqComp += "A"
		elif base == "C":
			seqComp += "G"
		elif base == "G":
			seqComp += "C"
		elif base == 'U':
			seqComp += "A"
		elif base == "N":
			if rule == 'N2-':
				seqComp += '-'
			elif rule == 'N2N':
				seqComp += "N"
		elif base == "-":
			seqComp += "N"

		# If Character not any of above assign it as N
		else:
			seqComp += "N"

	if reverse:
		return(seqComp[::-1])
	else:
		return(seqComp)
	
# Secondary Structure Filter
def SSIdentification(SeqOne, SeqTwo, ReverseOrientation, FixedBack=False ,threshold=4):

	# Nucleotide Dict
	NucDict = {'A':'T',
			   'T':'A',
			   'C':'G',
			   'G':'C',
				}

	# Maximum Binding sites
	MaxBindingSites = 0
	MaxBindingString = ''
	MaxBindingPercentage = 0

	# Hard Fail Sites
	MaxHardFailScore = 0
	HardFail = False
	HardFailString = ''

	# Max length of string according to shift.
	MaxLength = len(SeqOne) + len(SeqTwo) - 1

	# Add white space to end of sequences
	SeqOneNorm = SeqOne + ' '*(MaxLength-len(SeqOne))
	SeqTwoNorm = SeqTwo + ' '*(MaxLength-len(SeqTwo))
	SeqTwoReversed = SeqTwo[::-1] + ' '*(MaxLength-len(SeqTwo))


	if ReverseOrientation == True:
		CombosToCheck = [(SeqTwoNorm,SeqOneNorm),
						(SeqOneNorm,SeqTwoNorm),
						(SeqOneNorm,SeqTwoReversed),
						(SeqTwoReversed,SeqOneNorm)]
	else:
		CombosToCheck = [(SeqTwoNorm,SeqOneNorm),
						(SeqOneNorm,SeqTwoNorm)]




	# Loop through var pairs whereby the first element will be shifted
	for VarPair in CombosToCheck:

		# Loop through possible shift positions
		for i in list(range(VarPair[0].count(' ')+1)):


			if i == 0:
				DynamicSeq = VarPair[0]
			else:
				DynamicSeq = ' '*i + VarPair[0][:-i]

			DyanimicSeqList = list(DynamicSeq)
			FixedSeqList = list(VarPair[1])


			# This shall house the syntax to represent binding
			PossibleBindingString = ''

			for StringPos in list(range(len(DyanimicSeqList))):
				if DyanimicSeqList[StringPos] in list(NucDict.keys()):
					if NucDict[DyanimicSeqList[StringPos]] == FixedSeqList[StringPos]:
						PossibleBindingString += '|'
					else:
						PossibleBindingString += '-'
				else:
					PossibleBindingString += '-'

			NumberOfBindingMatches = PossibleBindingString.count('|')
			CompleteBindingString = DynamicSeq + '\n' + PossibleBindingString + '\n' + VarPair[1]


			# Fixed String
			if VarPair[1] == SeqOneNorm:
				FiveIndex = 0
				ThreeIndex = len(SeqOne)

			# Dyamic String
			else:
				FiveIndex = i
				ThreeIndex = i + len(SeqOne)


			UpperLimit = FiveIndex+22
			LowerLimit = ThreeIndex-22
			if LowerLimit <0:
				LowerLimit = 0


			# Determine 5 Prime Counts
			FivePrimeCounts = PossibleBindingString[FiveIndex:UpperLimit]

			# Determine 3 Prime Counts
			ThreePrimeCounts = PossibleBindingString[LowerLimit:ThreeIndex]


			weightings = [3,2,1.5]
			ThreePrimeLoc = [-1,-2,-3]
			FivePrimeLoc = [0,1,2]


			OriginalScore = [FivePrimeCounts,ThreePrimeCounts]
			IndexLocations = [FivePrimeLoc,ThreePrimeLoc]

			AdjustedWeights = []
			for ib in [0,1]:
				TempScore = OriginalScore[ib].count('|') - OriginalScore[ib].count('-')
				Indexes = IndexLocations[ib]
				for iz in list(zip(Indexes,weightings)):
					if OriginalScore[ib][iz[0]] == '|':
						TempScore += iz[1] - 1
				AdjustedWeights.append(TempScore)

			if max(AdjustedWeights) >= 21.5:
				HardFail = True
				HardFailString = CompleteBindingString


			if MaxBindingSites < NumberOfBindingMatches:
				MaxBindingSites = NumberOfBindingMatches
				MaxBindingString = CompleteBindingString

				if FixedBack == False:
					Denom = min([len(SeqOne),len(SeqTwo)])
				else:
					Denom = len(SeqOne)

				MaxBindingPercentage = (MaxBindingSites/Denom)*100

	return (MaxBindingPercentage,MaxBindingString, HardFail, HardFailString)

## Background Binding Check = TO IMPROVE
def BlastnBackgroundCheck(seq,AllParameter):


	MaxBackgroundScoreBindingScore = 0
	MaxScoreBackSeq = ''
	HardFailBoolean = False

	RIS = str(random.randint(0,1000000))


	#Create temp fasta file
	db_name = os.path.basename(AllParameter.BlastnDBName)
	file_id = "{}_{}_{}".format(
		make_safe_file_label(AllParameter.PrimerName),
		make_safe_file_label(db_name),
		make_safe_file_label(AllParameter.BackgroundSearchSensitivity)
	)
	db_output_dir = get_db_output_dir(AllParameter.PrimerBlastnOutput, AllParameter.BlastnDBName)
	os.makedirs(db_output_dir, exist_ok=True)
	input_filename = os.path.join(
		db_output_dir,
		"{}_{}_Blastn_Input.fa".format(file_id, RIS)
	)
	output_filename = os.path.join(
		db_output_dir,
		"{}_{}_Blastn_Output.csv".format(file_id, RIS)
	)
    
	with open(input_filename, 'w') as tempfastainput:
		tempfastainput.write('>Temp_Blastn_Fasta\n{}\n'.format(seq))

	# Parameters default for basic run
	Penalty = '-2'
	WordSize = '4'
	if AllParameter.BackgroundSearchSensitivity == 'Advanced':
		Penalty = '-1'

	elif AllParameter.BackgroundSearchSensitivity == 'Fast':
		Penalty = '-3'
		WordSize = '7'

	elif AllParameter.BackgroundSearchSensitivity == 'Very Advanced':
		Penalty = '-1'
		WordSize = '3'



	#Triggure Blastn command
	blastncommandrun = (
    f"{AllParameter.BlastnPath} "
    f"-word_size {WordSize} "
    f"-gapopen 5 -gapextend 2 -reward 1 "
    f"-penalty {Penalty} "
    f"-evalue {AllParameter.Evalue} "
    f"-query {input_filename} "
    f"-db {AllParameter.BlastnDBName} "
    f"-out {output_filename} "
    f'-outfmt "10 sseqid pident qstart qend sstart send evalue gaps sstrand"'
)
    
	blastn_run = subprocess.run(
		blastncommandrun,
		shell=True,
		stdout=subprocess.PIPE,
		stderr=subprocess.PIPE,
		text=True
	)
	print(blastncommandrun)

	# Hard fail on BLAST execution problems (missing DB, bad args, etc.)
	if blastn_run.returncode != 0:
		raise RuntimeError(
			"BLASTn failed (exit code {}):\n{}\nCommand: {}".format(
				blastn_run.returncode,
				blastn_run.stderr.strip(),
				blastncommandrun
			)
		)

	# Try to read dataframe (may be empty if no alignments found)
	try:

		ShorterBackground = False

		if not os.path.exists(output_filename):
			raise FileNotFoundError(output_filename)
		blastnoutdf = pd.read_csv(output_filename, header=None)
		blastnoutdf.columns=['Background_SeqID','Percentage Identity','qStart','qEnd','BackSeq_Start','BackSeq_End','Evalue','Number Of Gaps','Strand']
		blastnoutdf['Cross Reactivity Score'] = ((((blastnoutdf['qEnd']+1) - blastnoutdf['qStart'])*(blastnoutdf['Percentage Identity']/100))/len(seq))*100
		blastnoutdf['Advanced Cross Reactivity Percentage'] = pd.Series(index=blastnoutdf.index, dtype='float64')
		blastnoutdf['Advanced Cross Reactivity Percentage String'] = pd.Series(index=blastnoutdf.index, dtype='object')
		blastnoutdf['Cross Reactivity Hard Fail'] = pd.Series(index=blastnoutdf.index, dtype='bool')
		blastnoutdf['Cross Reactivity Hard Fail String'] = pd.Series(index=blastnoutdf.index, dtype='object')
		blastnoutdf = blastnoutdf.sort_values(by=['Cross Reactivity Score'],ascending=False)


		for blastoutindex in blastnoutdf.index.tolist():

			ReferenceID = blastnoutdf.loc[blastoutindex,'Background_SeqID']
			if ReferenceID.count("|") == 2:
				CleanRefID = ReferenceID[ReferenceID.find("|")+1:-1]
			else:
				CleanRefID = ReferenceID

			# If Background Seq Is (+) Sense
			if blastnoutdf.loc[blastoutindex,'Strand']=='plus':

				UpperExtension = (len(seq)-blastnoutdf.loc[blastoutindex,'qEnd']) + blastnoutdf.loc[blastoutindex,'BackSeq_End']
				LowerExtension = blastnoutdf.loc[blastoutindex,'BackSeq_Start'] - blastnoutdf.loc[blastoutindex,'qStart']+1

				if LowerExtension<0:
					LowerExtension = 0
					ShorterBackground = True

				SamToolsCommand = '{} faidx {} {}:{}-{} -o Adv_{}_{}_{}.fa'.format(AllParameter.SamtoolsPath,
															   AllParameter.BackgroundCheck,
															   CleanRefID,
															   LowerExtension,
															   UpperExtension,
															   seq,
															   CleanRefID,
															   RIS)

			# If Background Seq Is (-) Sense
			else:
				UpperExtension = blastnoutdf.loc[blastoutindex,'BackSeq_Start'] +  blastnoutdf.loc[blastoutindex,'qStart']-1
				LowerExtension = blastnoutdf.loc[blastoutindex,'BackSeq_End'] - (len(seq)-blastnoutdf.loc[blastoutindex,'qEnd'])


				if LowerExtension<0:
					LowerExtension = 0
					ShorterBackground = True

				SamToolsCommand = '{} faidx -i {} {}:{}-{} -o Adv_{}_{}_{}.fa'.format(AllParameter.SamtoolsPath,
																			   AllParameter.BackgroundCheck,
																			   CleanRefID,
																			   LowerExtension,
																			   UpperExtension,
																			   seq,
																			   CleanRefID,
																			   RIS)

			# Run Samtools Command
			samtools_run = subprocess.run(
				SamToolsCommand,
				shell=True,
				stdout=subprocess.DEVNULL,
				stderr=subprocess.PIPE,
				text=True
			)
			if samtools_run.returncode != 0:
				print("samtools faidx failed:\n{}".format(samtools_run.stderr.strip()))
				continue

			# Obtain Sequence
			adv_fasta = 'Adv_{}_{}_{}.fa'.format(seq,CleanRefID,RIS)
			if not os.path.exists(adv_fasta):
				print("Expected samtools output was not created: {}".format(adv_fasta))
				continue
			fastadict = FastaToDict(adv_fasta)
			if not fastadict:
				print("samtools output fasta was empty: {}".format(adv_fasta))
				os.remove(adv_fasta)
				continue

			# Extract Sequence & Complement
			ExtraSeq = list(fastadict.values())[0]
			ComplementSeq = getComplement(ExtraSeq)

			# Bug Fix 2020-07-06 - I.e. Only run if global alignment is complete
			if len(ComplementSeq) == len(seq):

				# Run SS Check Function
				BackgroundMaxBindingPercentage, BackgroundMaxBindingString, BackgroundHardFail, BackgroundString = SSIdentification(seq, ComplementSeq, False, ShorterBackground)

				# Add to Blastn DataFrame
				blastnoutdf.loc[blastoutindex,'Advanced Cross Reactivity Percentage'] = BackgroundMaxBindingPercentage
				blastnoutdf.loc[blastoutindex,'Advanced Cross Reactivity Percentage String'] = BackgroundMaxBindingString
				blastnoutdf.loc[blastoutindex,'Cross Reactivity Hard Fail'] = BackgroundHardFail
				blastnoutdf.loc[blastoutindex,'Cross Reactivity Hard Fail String'] = BackgroundString


			# Remove Advance Samtools Generated String
			os.remove(adv_fasta)


		# Save Clean Blast Output
		blastnoutdf = blastnoutdf.sort_values(by=['Advanced Cross Reactivity Percentage'],ascending=False)
		blastnoutdf.to_csv(
			os.path.join(db_output_dir, '{}_Blastn_Output.csv'.format(file_id)),
			index=None
		)
		IndexOfInterest = blastnoutdf.index.tolist()[0]

		MaximumPercentageMatch = blastnoutdf.loc[IndexOfInterest,'Advanced Cross Reactivity Percentage']
		MaxHomologyBackgroundSeq = blastnoutdf.loc[IndexOfInterest,'Background_SeqID']


		if True in blastnoutdf['Cross Reactivity Hard Fail'].unique():
			HardFailBoolean = True


	# If dataframe empty e.g. no alignments at all
	except pd.errors.EmptyDataError:
		MaximumPercentageMatch = 0
		MaxHomologyBackgroundSeq = ''

	if MaximumPercentageMatch > MaxBackgroundScoreBindingScore:
		MaxBackgroundScoreBindingScore = MaximumPercentageMatch
		MaxScoreBackSeq = MaxHomologyBackgroundSeq

	if os.path.exists(input_filename):
		os.remove(input_filename)
        
	if os.path.exists(output_filename):
		os.remove(output_filename)
        
	return (MaxBackgroundScoreBindingScore, MaxScoreBackSeq, HardFailBoolean)

class AllParameter:
    def __init__(self, args=None): 
        script_dir = os.path.dirname(os.path.abspath(__file__))

        # Check if terminal arguments were passed, and assign them
        if args is not None:
            self.BlastnPath = getattr(args, 'blastn_path', 'blastn')
            self.SamtoolsPath = getattr(args, 'samtools_path', 'samtools')
        else:
            # Fallback strings if the class is initialized empty
            self.BlastnPath = 'blastn'
            self.SamtoolsPath = 'samtools'
            
        # Paths to executables
        self.BlastnPath = 'blastn'
        self.SamtoolsPath = 'samtools'

		# BLAST database (path + name prefix, no extension)
        self.BlastnDBName = os.path.join(script_dir, 'Databases', 'STEC')
        self.PrimerName = 'flic_R2'

        # Background FASTA file (used by samtools faidx)
        self.BackgroundCheck = os.path.join(script_dir, 'STEC.fna')

        # Output directory for BLAST files
        self.PrimerBlastnOutput = os.path.join(script_dir, 'Downloads')
        # Create the directory if it doesn't exist
        os.makedirs(self.PrimerBlastnOutput, exist_ok=True)

        # Sensitivity: 'Advanced', 'Fast', or 'Standard' (default)
        self.BackgroundSearchSensitivity = 'Advanced'

        # BLAST E-value threshold
        self.Evalue = '1000'

def parse_args():
    # 1. Safe fallback for __file__ if run inside interactive cells
    try:
        script_dir = Path(__file__).resolve().parent
    except NameError:
        script_dir = Path.cwd()
        
    defaults = AllParameter(args=None) # Instantiate a default params layout

    parser = argparse.ArgumentParser(description="Run BLASTn background checks for a primer FASTA.")
    parser.add_argument(
        "--primer",
        default=str(script_dir / "flic_F2.txt"),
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
    
    # 2. Use parse_known_args() so Jupyter kernel strings (-f) don't crash it
    args, unknown = parser.parse_known_args()
    return args

        
def main():
    # 1. Parse the flags you type into the terminal
    args = parse_args()
    
    # 2. Build parameters using the arguments
    params = AllParameter(args)

    params.BlastnPath = args.blastn_path
    
    Fasta = FastaToDict('flic_R2.txt')
    params.PrimerName = Path('flic_R2.txt').stem
    query_sequence = list(Fasta.values())[0]
    complement = getComplement(query_sequence)
    SSCheck = SSIdentification(query_sequence, complement, True)
    print(SSCheck)
    
    start = datetime.now()
    print("Starting BLASTn Background Check at: {}".format(start.strftime("%Y-%m-%d %H:%M:%S")))
    
    BLAST = BlastnBackgroundCheck(query_sequence, params)
    print(BLAST)
    
    end = datetime.now()
    print("Process completed at: {}".format(end.strftime("%Y-%m-%d %H:%M:%S")))

# This line triggers the code block when you run the script from the terminal
if __name__ == "__main__":
    main()
