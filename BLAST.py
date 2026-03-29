## Background Binding Check = TO IMPROVE
def BlastnBackgroundCheck(seq,AllParameter):


	MaxBackgroundScoreBindingScore = 0
	MaxScoreBackSeq = ''
	HardFailBoolean = False

	RIS = str(random.randint(0,1000000))


	#Create temp fasta file
	tempfastainput = open('./{}/{}_{}_Blastn_Input.fa'.format(AllParameter.PrimerBlastnOutput,seq,RIS),'w')
	tempfastainput.write('>Temp_Blastn_Fasta\n{}\n'.format(seq))
	tempfastainput.close()


	# Parameters default for basic run
	Penalty = '-2'
	WordSize = '4'
	if AllParameter.BackgroundSearchSensitivity == 'Advanced':
		Penalty = '-1'

	elif AllParameter.BackgroundSearchSensitivity == 'Fast':
		Penalty = '-3'
		WordSize = '7'



	#Triggure Blastn command
	blastncommandrun = '{0} -word_size {5} -gapopen 5 -gapextend 2 -reward 1 -penalty {4} -evalue {7}  -query  {3}/{1}_{6}_Blastn_Input.fa -db {2}/{2} -out {3}/{1}_{6}_Blastn_Output.csv -outfmt "10 sseqid pident qstart qend sstart send evalue gaps sstrand" '.format(AllParameter.BlastnPath,
																																													 				   														seq,
																																																														 	AllParameter.BlastnDBName,
																																													 			  	   							 							AllParameter.PrimerBlastnOutput,
																																																															Penalty,
																																																															WordSize,
																																																															RIS,
																																																															AllParameter.Evalue)



	subprocess.call([blastncommandrun],shell=True)

	# Remove Blastn Input File
	os.remove('./{}/{}_{}_Blastn_Input.fa'.format(AllParameter.PrimerBlastnOutput,seq,RIS))

	# Try to read dataframe (may be empty if no alignments found)
	try:

		ShorterBackground = False

		blastnoutdf = pd.read_csv('{}/{}_{}_Blastn_Output.csv'.format(AllParameter.PrimerBlastnOutput,seq,RIS),header=None)
		blastnoutdf.columns=['Background_SeqID','Percentage Identity','qStart','qEnd','BackSeq_Start','BackSeq_End','Evalue','Number Of Gaps','Strand']
		blastnoutdf['Cross Reactivity Score'] = ((((blastnoutdf['qEnd']+1) - blastnoutdf['qStart'])*(blastnoutdf['Percentage Identity']/100))/len(seq))*100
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
			subprocess.call([SamToolsCommand],shell=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)

			# Obtain Sequence
			fastadict = FastaToDict('Adv_{}_{}_{}.fa'.format(seq,CleanRefID,RIS))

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
			os.remove('Adv_{}_{}_{}.fa'.format(seq,CleanRefID,RIS))

		# Remove Raw Blastn Output
		os.remove('{}/{}_{}_Blastn_Output.csv'.format(AllParameter.PrimerBlastnOutput,seq,RIS))

		# Save Clean Blast Output
		blastnoutdf = blastnoutdf.sort_values(by=['Advanced Cross Reactivity Percentage'],ascending=False)
		blastnoutdf.to_csv('{}/{}_Blastn_Output.csv'.format(AllParameter.PrimerBlastnOutput,seq),index=None)
		IndexOfInterest = blastnoutdf.index.tolist()[0]

		MaximumPercentageMatch = blastnoutdf.loc[IndexOfInterest,'Advanced Cross Reactivity Percentage']
		MaxHomologyBackgroundSeq = blastnoutdf.iloc[IndexOfInterest,0]


		if True in blastnoutdf['Cross Reactivity Hard Fail'].unique():
			HardFailBoolean = True


	# If dataframe empty e.g. no alignments at all
	except pd.errors.EmptyDataError:
		MaximumPercentageMatch = 0

	if MaximumPercentageMatch > MaxBackgroundScoreBindingScore:
		MaxBackgroundScoreBindingScore = MaximumPercentageMatch
		MaxScoreBackSeq = MaxHomologyBackgroundSeq


	return (MaxBackgroundScoreBindingScore, MaxScoreBackSeq, HardFailBoolean)