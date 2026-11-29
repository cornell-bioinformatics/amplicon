#!/usr/bin/env python3

import logging
from os import listdir
from os.path import isfile, join
import distutils.spawn
import argparse
from pathlib import Path
import os
import sys
from collections import Counter 
from math import log
import subprocess
from operator import itemgetter
import multiprocessing
import re
import traceback
import glob
import json
import hashlib

from Bio import SeqIO

from collections import defaultdict

#import uuid
#from scipy import stats
#import numpy as np
#import itertools



## dependency on BioHPC
#export PATH=/programs/muscle:$PATH:/programs/bbmap-38.45:$PATH

#some constants
haplotypeAvgToLengthRatio =2 #For each marker, if an allele has less than 1/haplotypeAvgToLengthRatio of the averagelength, this allele is skipped

    
bbmergeCMD="bbmerge.sh"
cutadaptCMD = "cutadapt"
baseWorkdir = "/workdir"


def main():

    commandLine = " ".join(sys.argv[1:])

    global args
    global sampleList
    global doneSamples
    global sampleToFileList
    global markerList
    global primerFile
    global tagBySampleDir
    global markerDir
    global HapGTFile
    global HapMatrixFile
    global readCountMatrixFile
    global alleleFastaFile
    global topAlleleFastaFile
    global inputMode
    global primerOri
    global resultDir
    global qcPass

    parser = argparse.ArgumentParser(description='Run GATK Haplotype Caller on ampseq data.')

    # Required arguments
    parser.add_argument('-s','--sample',type=str,required=True,help='Sample file. Tab delimited text file with 3 or 4 columns: sample_Name, plate_well, fastq_file1, (optional)fastq_file2. Plate_well is a string to uniquely define sample if sample names are duplicated. If you do not have plate_well information, duplicate the sample_Name column.')
    parser.add_argument('-k','--key',type=str,required=True,help='Key file. Tab delimited text file with 3 columns: amplicon name, 5 prime sequence, 3 prime sequence')
    parser.add_argument('-o','--output',type=str,required=True,help='Output directory')


    # Optional arguments
    parser.add_argument('-i','--skip',type=str,required=False,default="",help='Skip steps. e.g. "-i 12" to skip steps 1 and 2. the steps are: 1. split reads by primers (params: -l -n -r -z -v --ori --mode and the key file); 2. identify haplotypes across population (params: -c -q -m -g -w); 3 call genotypes (params: -a -p). Steps 2 and 3 can be rerun with different parameters using "-i 1", optionally with --runName to keep each result set')
    parser.add_argument('-j','--job',type=int,required=False,default=8,help='Number of simultaneous jobs. Default:8')
    parser.add_argument('-t','--thread',type=int,required=False,default=1,help='Number of threads per job. Default:1')
    parser.add_argument('-c','--minSamplePerHaplotype',type=int,required=False,default=10,help='Minimum number of samples per haplotypes. Default:10')
    parser.add_argument('-q','--minReadsPerHaplotype',type=int,required=False,default=0,help='Minimum number of reads across all samples per haplotypes. Default:0')
    parser.add_argument('-n','--maxHaplotypePerSample',type=int,required=False,default=20,help='Maximum number of unique haplotypes per sample in the first pass, no matter what the ploidy level of the individual. Default:20')
    parser.add_argument('-m','--maxHaplotypeInPopulation',type=int,required=False,default=1000,help='Maximum number of haplotypes per marker in the population. Default:1000')
    parser.add_argument('-a','--maf',type=float,required=False,default=0.01,help='Minimum minor allele frequency Default:0.01')
    parser.add_argument('-l','--minHaplotypeLength',type=int,required=False,default=50,help='Minimum haplotype length (after removing the primers. It must be an integer 1 or larger.) Default:50')
    parser.add_argument('-d','--mergeDuplicate',type=int,required=False,default=0,help='Whether to merge samples with same name. If two samples with same name and same plate_well, they will always be merged. 1: merge; 0: not merge and the duplicated sample will be named <sampleName>__<index starting from 1> . Default:0')
    parser.add_argument('-p','--ploidy',type=int,required=False,default=2,help='Ploidy, default 2')
    parser.add_argument('-r','--maxAlleleReadCountRatio',type=int,required=False,default=20,help='Maximum read count ratio between the two alleles in each sample, default 20')
    parser.add_argument('-z','--primerErrorRate',type=float,required=False,default=0.1,help='Mismatch rate between pcr primer and reads, default 0.1')
    parser.add_argument('-g','--tagFasta',type=str,required=False,help='tag fasta file, sequence tag name should be >markerNam#alleleID, e.g. >rh_chr9_9574105#31')
    parser.add_argument('-w','--novelTag',type=int,required=False,default=0, help='call novel alleles not defined in tagFasta. must be combined with -g. 0: no novel alleles; 1 : novel allele marked as n#; 2: novel allelele with ID continued from existing allele series.')
    parser.add_argument('-u','--restart',type=int,required=False,default=0,help='set to 1 to restart from crashed point in step 1. Default:0')
    parser.add_argument('-X','--xmx',type=str,required=False,default="3g",help='Java max heap per bbmerge job, e.g. 4g. Passed as -Xmx to bbmerge.sh. Total memory use is about job x xmx. Default: 3g. Set to "" to let bbmerge decide from free memory (may run out of memory with many jobs)')
    parser.add_argument('--minMergedReads',type=int,required=False,default=10000,help='Paired-end mode only: a sample with fewer merged read pairs than this is marked as failed (listed in failed_samples.txt) and excluded from steps 2 and 3. It is checked at the start of steps 2/3 from the merged read counts saved in step 1, so it can be changed without rerunning step 1. Set 0 to disable. Default:10000')
    parser.add_argument('--runName',type=str,required=False,default="",help='Put the outputs of steps 2 and 3 (markerDir, hap_genotype*, fasta, failed_samples.txt, sample_qc.txt, filter summaries) in <output>/<runName>/ instead of <output>/. Step 1 results (tagBySampleDir) are shared, so you can rerun steps 2/3 (-i 1) with different parameters (-c -q -a -m -p -g -w --minMergedReads ...) and keep each result set. Default: empty, use <output>/')
    parser.add_argument('-v','--maxReads',type=str,required=False,default="-1",help='Maximum read pairs per sample to be used in genotyping. Set to 20m for 20 million. Default:-1 to use all reads in fastq files')
    parser.add_argument('--mode',type=int,required=False,default=1,help='1: paired end fastq.gz file;  2: genome contigs. 3: single end fastq file. Default:1')
    parser.add_argument('--ori',type=int,required=False,default=1, help='1: regular primer orientation (F-R);  2: DArTag primer (F-F). Default:1')

    if sys.version_info[0] < 3:
        raise Exception("This code requires Python 3.")

    args=parser.parse_args()

    inputMode = int(args.mode)
    if (inputMode == 1):
        print ("Input data is paired-end amplicon.")
    elif (inputMode == 2):
        args.novelTag = 1
        args.maf = 0
        args.minSamplePerHaplotype = 1
        print ("Input data is genome contigs.")
    elif (inputMode == 3):
        print ("Input data is single end amplicon.")
    else:
        print ("--mode must be 1, 2 or 3.")
        sys.exit()
        
    #check dependency
    if distutils.spawn.find_executable("bbmerge.sh") is None:
        if os.path.isfile("/programs/bbmap-38.45/bbmerge.sh"):
            #cornell biohpc path to bbmap software
            bbmergeCMD= "/programs/bbmap-38.45/bbmerge.sh"
        elif inputMode==1:
            print("bbmerge.sh from bbmap is required for paired-end data. It must be in $PATH")
            sys.exit()
        else:
            print("bbmap is not needed for this mode.")

    if distutils.spawn.find_executable(cutadaptCMD) is None:
        print("cutadapt is required for paired-end data. It must be in $PATH")
        sys.exit()

    doneSamples = set()

    sampleList = []
    sampleToFileList = []
    markerList= []

    if (not os.path.isfile(args.sample)):
        parser.print_usage()
        print(f"Error: Sample file {args.sample} does not exist!")
        sys.exit()

    if (not os.path.isfile(args.key)):
        parser.print_usage()
        print(f"Error: Key file {args.key} does not exist!")
        sys.exit()


    if ((args.novelTag >0) and (args.tagFasta == None)):
        print(f"Error: the --novelTag parameter must be used together with --tagFasta parameter!")
        sys.exit()

    if (args.tagFasta != None):
        if (not os.path.isfile(args.tagFasta)):
            parser.print_usage()
            print(f"Error: Known haplotype allele file provided. But the file named '{args.tagFasta}' does not exist!")
            sys.exit()

    primerFile = f"{args.output}/primer.fa"
    tagBySampleDir = f"{args.output}/tagBySampleDir"
    args.runName = re.sub("[^A-Za-z0-9_.-]", "", args.runName)
    resultDir = f"{args.output}/{args.runName}" if args.runName else args.output
    markerDir = f"{resultDir}/markerDir"
    HapGTFile = f"{resultDir}/hap_genotype"
    HapMatrixFile = f"{resultDir}/hap_genotype_matrix"
    readCountMatrixFile = f"{args.output}/markerToSampleReadCountMatrix"
    alleleFastaFile = f"{resultDir}/HaplotypeAllele.fasta"
    topAlleleFastaFile = f"{resultDir}/topHaplotypeAllele.fasta"
    


    primerOri = int(args.ori)
    if (primerOri == 2):
        print ("Using DArTag primer orientation F-F.") 
    else:
        print ("Using regular primer orientation F-R.")

    
    if (not os.path.exists(args.output)):
        os.mkdir(args.output)
    if (not os.path.exists(tagBySampleDir)):
        os.mkdir(tagBySampleDir)
    if (not os.path.exists(resultDir)):
        os.mkdir(resultDir)
    if (not os.path.exists(markerDir)):
        os.mkdir(markerDir)


    logging.basicConfig(filename=args.output + '/run.log',level=logging.DEBUG)

    logging.debug(f"Command: {commandLine}")
    with open(f"{resultDir}/commands.txt", "a") as cfh0:
        cfh0.write(f"{commandLine}\n")

    # Process the key file, and prepare linked adapter as required by cutadapt
    primerfh = open(primerFile, "w")
    with open(args.key, 'r') as fhk:
        for line in fhk:
            if (not re.search("\w", line)):
                continue
            line = line.rstrip()
            fieldArray = line.split(sep="\t")
            if (len(fieldArray) < 3):
                print(f"Error: some row in the key file {args.key} have less than 3 columns!")
                sys.exit()
            markerName = re.sub("\W", "", fieldArray[0])
            markerList.append(markerName);
            primer1 = re.sub("\W", "", fieldArray[1])
            primer2 = re.sub("\W", "", fieldArray[2])
            if primerOri==1:
                primer2 = revcom(primer2);
            if (inputMode==1) or (inputMode==3):
                primerfh.write(f">{markerName}\n^{primer1}...{primer2}\n")
            elif (inputMode==2):
                primerfh.write(f">{markerName}\n{primer1}...{primer2}\n")

        fhk.close()
    primerfh.close()

    if (inputMode==1):
        #process sample file for inputMode 1, paired end reads
        ## first check and merge duplicate samples
        checkSampleDup = {}
        fileMerged = {}
        countSampleFile = 0
        with open(args.sample, 'r') as fhs:
            for line in fhs:
                if (not re.search("\w", line)):
                    continue
                line = line.rstrip()
                fieldArray = line.split(sep="\t")
                sampleName = re.sub("\s", "", fieldArray[0])
                plateWell = re.sub("\s", "", fieldArray[1])
                countSampleFile +=1
                
                if (args.mergeDuplicate == 0):
                    if sampleName !=plateWell :
                        sampleName = sampleName + "__" + plateWell
                if (sampleName in checkSampleDup):
                    checkSampleDup[sampleName].append((fieldArray[2], fieldArray[3]))
                else:
                    checkSampleDup[sampleName] = [(fieldArray[2], fieldArray[3])]
            fhs.close()
        print (f"Input sample file sets {countSampleFile}")
        # execute file merging only if step 1 not skipped


        for sampleName, files in checkSampleDup.items():
            if (len(files)>1):
                ### merge
                file1List = ""
                file2List = ""
                for fff in files:
                    file1List+= " " + fff[0]
                    file2List+= " " + fff[1]
                
                attachGZ = ""
                if (".gz" in file1List):
                    attachGZ = ".gz"

                ## execute merging only if 1 not skipped
                if ("1" not in args.skip) and (args.restart == 0):
                    mergeCmd1 = f"cat {file1List} > {sampleName}.merged.R1.fastq{attachGZ}"
                    mergeCmd2 = f"cat {file2List} > {sampleName}.merged.R2.fastq{attachGZ}"

                    logging.debug(f"Merging: {mergeCmd1}")
                    logging.debug(f"Merging: {mergeCmd2}")
                    os.system(mergeCmd1)
                    os.system(mergeCmd2)

                fileMerged[sampleName] = [f"{sampleName}.merged.R1.fastq{attachGZ}", f"{sampleName}.merged.R2.fastq{attachGZ}"]
        dupCount = len(fileMerged)
        print (f"Merged dup samples {dupCount}")

        with open(args.sample, 'r') as fhs:
            for line in fhs:
                if (not re.search("\w", line)):
                    continue
                line = line.rstrip()
                fieldArray = line.split(sep="\t")
                if (len(fieldArray) < 4):
                    print(f"Error: In mode 1, sample file must have at least four columns, and with no header line. Single-end reads are not supported now. Will be added later")
                    sys.exit()

                sampleName = re.sub("\s", "", fieldArray[0]).strip()
                plateWell = re.sub("\s", "", fieldArray[1]).strip()

                if (args.mergeDuplicate == 0):
                    if sampleName != plateWell:
                        sampleName = sampleName + "__" + plateWell


                if (sampleName in fileMerged):
                    if (fileMerged[sampleName] == "done"):
                        continue
                    else:
                        fieldArray[2] = fileMerged[sampleName][0]
                        fieldArray[3] = fileMerged[sampleName][1]
                        fileMerged[sampleName] = "done"

                if (sampleName in sampleList):
                    continue
                sampleList.append(sampleName)

                if ((not os.path.isfile(fieldArray[2])) and  ("1" not in args.skip)):
                    print(f"Error: Sample fastq file {fieldArray[2]} does not exist!")
                    sys.exit()
                if ((not os.path.isfile(fieldArray[3])) and ("1" not in args.skip)):
                    print(f"Error: Sample fastq file {fieldArray[3]} does not exist!")
                    sys.exit()
                    
                sampleToFileList.append((sampleName, fieldArray[2], fieldArray[3]))
    if (inputMode==2):
        with open(args.sample, 'r') as fhs:
            for line in fhs:
                if (not re.search("\w", line)):
                    continue
                line = line.rstrip()
                fieldArray = line.split(sep="\t")
                if (len(fieldArray) < 2):
                    print(f"Error: In mode 2, sample file must have at least two columns, and with no header line. Single-end reads are not supported now. Will be added later")
                    sys.exit()

                sampleName = re.sub("\s", "", fieldArray[0])
                fileName = re.sub("\s", "", fieldArray[1])

                if ((not os.path.isfile(fileName)) and  ("1" not in args.skip)):
                    print(f"Error: Sample fastq file {fileName} does not exist!")
                    sys.exit()
                    
                if (sampleName in sampleList):
                    continue
                sampleList.append(sampleName)
                    
                sampleToFileList.append((sampleName, fileName, ""))

    if (inputMode==3):
        #process sample file for inputMode 3, single end 
        ## first check and merge duplicate samples
        checkSampleDup = {}
        fileMerged = {}
        countSampleFile = 0
        with open(args.sample, 'r') as fhs:
            for line in fhs:
                if (not re.search("\w", line)):
                    continue
                line = line.rstrip()
                fieldArray = line.split(sep="\t")
                sampleName = re.sub("\s", "", fieldArray[0])
                plateWell = re.sub("\s", "", fieldArray[1])
                countSampleFile +=1
                
                if (args.mergeDuplicate == 0):
                    if sampleName!=plateWell:
                        sampleName = sampleName + "__" + plateWell
                if (sampleName in checkSampleDup):
                    checkSampleDup[sampleName].append((fieldArray[2]))
                else:
                    checkSampleDup[sampleName] = [(fieldArray[2])]
            fhs.close()
        print (f"Input sample file sets {countSampleFile}")
        # execute file merging only if step 1 not skipped


        for sampleName, files in checkSampleDup.items():
            if (len(files)>1):
                ### merge
                file1List = ""
                file2List = ""
                for fff in files:
                    file1List+= " " + fff[0]
                
                attachGZ = ""
                if (".gz" in file1List):
                    attachGZ = ".gz"

                ## execute merging only if 1 not skipped
                if ("1" not in args.skip) and (args.restart == 0):
                    mergeCmd1 = f"cat {file1List} > {sampleName}.merged.R1.fastq{attachGZ}"

                    logging.debug(f"Merging: {mergeCmd1}")
                    os.system(mergeCmd1)

                fileMerged[sampleName] = [f"{sampleName}.merged.R1.fastq{attachGZ}"]
        dupCount = len(fileMerged)
        print (f"Merged dup samples {dupCount}")

        with open(args.sample, 'r') as fhs:
            for line in fhs:
                if (not re.search("\w", line)):
                    continue
                line = line.rstrip()
                fieldArray = line.split(sep="\t")
                if (len(fieldArray) < 3):
                    print(f"Error: In mode 3, sample file must have at least three columns, and with no header line.")
                    sys.exit()

                sampleName = re.sub("\s", "", fieldArray[0])
                plateWell = re.sub("\s", "", fieldArray[1])

                if (args.mergeDuplicate == 0):
                    if sampleName!=plateWell:
                        sampleName = sampleName + "__" + plateWell


                if (sampleName in fileMerged):
                    if (fileMerged[sampleName] == "done"):
                        continue
                    else:
                        fieldArray[2] = fileMerged[sampleName][0]
                        fileMerged[sampleName] = "done"

                if (sampleName in sampleList):
                    continue
                sampleList.append(sampleName)

                if ((not os.path.isfile(fieldArray[2])) and  ("1" not in args.skip)):
                    print(f"Error: Sample fastq file {fieldArray[2]} does not exist!")
                    sys.exit()

                    
                sampleToFileList.append((sampleName, fieldArray[2], ""))                
    # split the read by primers, and remove primer from each read, and collapase identical reads, and keep top <arg.maxHaplotypePerSample> tags per sample
    if ("1" not in args.skip):
        logging.info("Step 1: splitByPrimer")
        splitByPrimer()

    # QC checkpoint: decide which samples are usable (writes failed_samples.txt and sample_qc.txt)
    qcPass = set(sampleList)
    if (("2" not in args.skip) or ("3" not in args.skip)):
        if ("1" in args.skip):
            checkStep1Consistency()
        qcSamples()

    # get sequence tag list across population
    if ("2" not in args.skip):
        logging.info("Step 2: getTagList")
        getTagList()

    # callHapGenotypes
    if ("3" not in args.skip):
        logging.info("Step 3: call haplotype genotypes")
        callHapGenotypes()

    # convert to LepMap output
    #logging.info("Step 4: output LepMap file")
    #toLepMap()


def splitByPrimer():
    countOfSamples = len(sampleToFileList)
    print(f"Total samples: {countOfSamples}")
    logging.debug(f"Total samples: {countOfSamples}")
    print("Run splitByPrimer ")
    logging.debug(sampleToFileList)
#        print ("Checking bbmerge.sh: ")
#        if (not checkApp("bbmerge.sh")):
#            sys.exit()
#        if (not checkApp("cutadapt")):
#            sys.exit()



    # step-1 parameters are saved, so a restart (-u 1) can never silently mix results made with different parameters
    paramFile = f"{args.output}/step1.params"
    step1Params = getStep1Params()
    if (args.restart == 1 and os.path.isfile(paramFile)):
        with open(paramFile) as pfh:
            oldParams = json.load(pfh)
        diff = {k: (oldParams.get(k), v) for k, v in step1Params.items() if oldParams.get(k) != v}
        if diff:
            sys.exit(f"ERROR: cannot restart step 1 (-u 1): these step-1 parameters differ from the earlier run (old, new): {diff}. Rerun step 1 without -u 1 (this redoes all samples).")
    else:
        with open(paramFile, "w") as pfh:
            json.dump(step1Params, pfh, indent=1)

    # a sample is finished only if all of its result files exist (they are published atomically at the end of the sample)
    runList = sampleToFileList
    if (args.restart == 1):
        runList = []
        for sss in sampleToFileList:
            if all(os.path.isfile(f"{tagBySampleDir}/{sss[0]}.{ext}") for ext in ("tbs", "readcount", "mergedcount")):
                doneSamples.add(sss[0])
            else:
                runList.append(sss)
        print(f"Processed samples from restart point: {len(doneSamples)}")
        logging.debug(f"Processed samples from restart point: {len(doneSamples)}")
        print(f"Samples needed to be processed: {len(runList)}")
        logging.debug(f"Samples needed to be processed: {len(runList)}")

    pool = multiprocessing.Pool(processes= args.job)
    results = pool.starmap(splitByCutadapt, runList, chunksize=1)
    pool.close()
    pool.join()

    nTechFail = sum(1 for r in results if r != 1)
    if (nTechFail > 0):
        qcSamples()   # writes failed_samples.txt with the checkpoint and reason of each failure
        sys.exit(f"ERROR: {nTechFail} sample(s) failed in step 1 (listed in {resultDir}/failed_samples.txt). Fix the cause (see {args.output}/run.log), then rerun with -u 1 to redo only the failed samples.")

    mmFh = open (readCountMatrixFile, "w")
    mmFh.write("\t")
    mmFh.write("\t".join(markerList))
    mmFh.write("\n")
    mmFh.close()
    os.system(f"cat {tagBySampleDir}/*.readcount >> {readCountMatrixFile}")
    # .readcount/.mergedcount files are kept (small) so that a restart (-u 1) and the QC checkpoint still have them


def getStep1Params():
    params = {k: str(getattr(args, k)) for k in ["mode","ori","primerErrorRate","minHaplotypeLength","maxHaplotypePerSample","maxAlleleReadCountRatio","maxReads"]}
    with open(primerFile, "rb") as pfh:
        params["primers_md5"] = hashlib.md5(pfh.read()).hexdigest()
    return params


def checkStep1Consistency():
    """Used when step 1 is skipped: the .tbs files must come from the same primers/key file as the current command."""
    paramFile = f"{args.output}/step1.params"
    if not os.path.isfile(paramFile):
        print("WARNING: no step1.params found; cannot verify the .tbs files were made with the current key file and step-1 parameters.")
        logging.warning("no step1.params found")
        return
    with open(paramFile) as pfh:
        old = json.load(pfh)
    new = getStep1Params()
    if old.get("primers_md5") != new["primers_md5"]:
        sys.exit("ERROR: the key file (primers) differs from the one used in step 1, so the existing .tbs files do not match it. Rerun step 1 (without -i 1).")
    diff = {k: (old.get(k), v) for k, v in new.items() if old.get(k) != v}
    if diff:
        msg = f"WARNING: step-1 parameters in this command differ from those used to make the .tbs files (old, new): {diff}. Step 2/3 use the OLD (saved) ones."
        print(msg)
        logging.warning(msg)


def readSampleFile(sampleName, ext):
    fn = f"{tagBySampleDir}/{sampleName}.{ext}"
    if os.path.isfile(fn):
        with open(fn) as fh:
            return fh.read().strip()
    return None


def qcSamples():
    """QC checkpoint. Fills qcPass (samples used in steps 2 and 3) and writes
    failed_samples.txt (sample, checkpoint, detail) and sample_qc.txt (all samples) into resultDir."""
    global qcPass
    qcPass = set()
    failed = []
    with open(f"{resultDir}/sample_qc.txt", "w") as qfh:
        qfh.write("sample\tmerged_reads\tmarker_reads\tmarker_read_fraction\tstatus\n")
        for sampleName in sampleList:
            merged = readSampleFile(sampleName, "mergedcount")
            mergedInt = int(merged) if (merged is not None and merged.isdigit()) else None
            rc = readSampleFile(sampleName, "readcount")
            markerReads = sum(int(x) for x in rc.split("\t")[1:]) if rc else None
            frac = f"{markerReads/mergedInt:.3f}" if (markerReads is not None and mergedInt) else "NA"
            failInfo = readSampleFile(sampleName, "fail")
            if failInfo:
                cp, _, detail = failInfo.partition("\t")
                status = ("step1_" + cp, detail)
            elif (readSampleFile(sampleName, "tbs") is None) or (rc is None) or (merged is None):
                status = ("step1_incomplete", "step 1 result files missing (step 1 not run or not finished; rerun step 1 with -u 1)")
            elif os.path.getsize(f"{tagBySampleDir}/{sampleName}.tbs") == 0:
                status = ("empty_tbs", "step 1 produced no haplotype tags for this sample (no reads matched any primer)")
            elif (inputMode == 1) and (args.minMergedReads > 0) and (mergedInt is not None) and (mergedInt < args.minMergedReads):
                status = ("low_merged_reads", f"{mergedInt} merged read pairs < --minMergedReads {args.minMergedReads}")
            else:
                status = None
            qfh.write(f"{sampleName}\t{merged if merged is not None else 'NA'}\t{markerReads if markerReads is not None else 'NA'}\t{frac}\t{'PASS' if status is None else status[0]}\n")
            if status is None:
                qcPass.add(sampleName)
            else:
                failed.append((sampleName, status[0], status[1]))
    failFile = f"{resultDir}/failed_samples.txt"
    with open(failFile, "w") as ffh:
        ffh.write("sample\tcheckpoint\tdetail\n")
        for f in failed:
            ffh.write("\t".join(f) + "\n")
    msg = f"QC checkpoint: {len(qcPass)} of {len(sampleList)} samples pass; {len(failed)} failed (see {failFile})"
    print(msg)
    logging.info(msg)


def runCmd(cmd, sampleName, what):
    """Run a shell command (bash, pipefail). Raise if it fails so a sample is never reported done after a failed step."""
    returned_value = subprocess.call(f"set -o pipefail; {cmd}", shell=True, executable="/bin/bash")
    logging.info(f"{what} {sampleName} done: {returned_value}")
    if (returned_value != 0):
        raise RuntimeError(f"{what} failed for sample {sampleName} (exit code {returned_value}): {cmd}")


def splitByCutadapt(sampleName, file1, file2):
    """Returns 1 if the sample finished completely, 0 if it failed (partial results are removed)."""
    sampleDir = f"{args.output}/{sampleName}"
    tbsFile = f"{tagBySampleDir}/{sampleName}.tbs"
    rcFile = f"{tagBySampleDir}/{sampleName}.readcount"
    mcFile = f"{tagBySampleDir}/{sampleName}.mergedcount"
    failFile = f"{tagBySampleDir}/{sampleName}.fail"
    stage = "start"
    os.system(f"rm -f {failFile}")
    try:
        # always start from a clean sample directory, so leftovers of an interrupted run are never mixed in
        os.system(f"rm -rf {sampleDir}")
        os.mkdir(sampleDir)

        mergedCountStr = "NA"
        #contig the paired end reads
        if inputMode==1:
            xmxOpt = f"-Xmx{args.xmx} " if args.xmx else ""
            cmd = f"{bbmergeCMD} {xmxOpt}reads={args.maxReads} t={args.thread} tossbrokenreads in1={file1} in2={file2} outm={sampleDir}/contig.fastq"
            logging.info(f"Process {sampleName}: {cmd}")
            stage = "bbmerge"
            runCmd(cmd, sampleName, "contiging")
            if (not os.path.isfile(f"{sampleDir}/contig.fastq")):
                open(f"{sampleDir}/contig.fastq", "w").close()   # no merged reads at all: treated as 0 reads, flagged by the QC checkpoint
            mergedReads = int(subprocess.check_output(f"wc -l < {sampleDir}/contig.fastq", shell=True).decode().strip()) // 4
            logging.info(f"merged reads {sampleName}: {mergedReads}")
            mergedCountStr = str(mergedReads)   # minMergedReads is applied in qcSamples(), not here
            stage = "cutadapt"

            #run cutadapt to demultiplexing by primers
            cmd = f"{cutadaptCMD} --quiet -e {args.primerErrorRate} --minimum-length={args.minHaplotypeLength} --trimmed-only -g file:{primerFile} -o {sampleDir}/{{name}}.fastq {sampleDir}/contig.fastq "
            runCmd(cmd, sampleName, "demultiplexing")
        elif inputMode==2:
            stage = "cutadapt"
            #run cutadapt to demultiplexing by primers
            cmd = f"{cutadaptCMD} --quiet --revcomp --action=trim -e {args.primerErrorRate} --minimum-length={args.minHaplotypeLength} --trimmed-only -g \"file:{primerFile};min_overlap=10\" -o {sampleDir}/{{name}}.fasta {file1} "
            runCmd(cmd, sampleName, "demultiplexing")
        elif inputMode==3:
            stage = "cutadapt"
            #run cutadapt to demultiplexing by primers
            cmd = f"{cutadaptCMD} --quiet -e {args.primerErrorRate} --minimum-length={args.minHaplotypeLength} --trimmed-only -g file:{primerFile} -o {sampleDir}/{{name}}.fastq {file1} "
            runCmd(cmd, sampleName, "demultiplexing")
        #collapse identical reads
        stage = "collapse"
        tbsfh = open(tbsFile + ".tmp", "w")

        readCountMatrix = {}
        
        rcFh = open (rcFile + ".tmp", "w")
        rcFh.write(f"{sampleName}")
        if (inputMode==1) or (inputMode==3):
            for marker in markerList:
                readCount =0
                markerFile = f"{sampleDir}/{marker}.fastq"
                collapsedMarkerFile = f"{sampleDir}/{marker}.collapsed"
                if (os.path.exists(markerFile)):
                    cmd=f"awk 'NR%4==2' {markerFile}|LC_ALL=C sort |uniq -c |LC_ALL=C  sort -k1,1rn > {collapsedMarkerFile}"
                    runCmd(cmd, sampleName, f"collapsing {marker}")
                    tagCount = 0
                    topAlleleReadCount = 0
                    
                    with open(collapsedMarkerFile, 'r') as cfh:
                        for line in cfh:
                            [copyNumber, seqStr] = line.split()
                            copyNumber = int(copyNumber)
                            readCount += copyNumber
                            if (tagCount==0):
                                topAlleleReadCount = copyNumber
                            if (tagCount < args.maxHaplotypePerSample):
                                if ((topAlleleReadCount/copyNumber) < args.maxAlleleReadCountRatio):
                                    tagCount+=1
                                    tbsfh.write(f"{sampleName}\t{marker}\t{seqStr}\t{copyNumber}\n")
                        cfh.close()
                rcFh.write(f"\t{readCount}")
        if inputMode==2:
            for marker in markerList:
                readCount =0
                markerFile = f"{sampleDir}/{marker}.fasta"
                collapsedMarkerFile = f"{sampleDir}/{marker}.collapsed"
                if (os.path.exists(markerFile)):
                    cmd=f"awk 'NR%2==0' {markerFile}|LC_ALL=C sort |uniq -c |LC_ALL=C  sort -k1,1rn > {collapsedMarkerFile}"
                    runCmd(cmd, sampleName, f"collapsing {marker}")
                    tagCount = 0
                    topAlleleReadCount = 0
                    
                    with open(collapsedMarkerFile, 'r') as cfh:
                        for line in cfh:
                            [copyNumber, seqStr] = line.split()
                            copyNumber = int(copyNumber)
                            readCount += copyNumber
                            if (tagCount==0):
                                topAlleleReadCount = copyNumber
                            if (tagCount < args.maxHaplotypePerSample):
                                if ((topAlleleReadCount/copyNumber) < args.maxAlleleReadCountRatio):
                                    tagCount+=1
                                    tbsfh.write(f"{sampleName}\t{marker}\t{seqStr}\t{copyNumber}\n")
                        cfh.close()
                rcFh.write(f"\t{readCount}")
                
                
        tbsfh.close()
        rcFh.write("\n")
        rcFh.close()
        # publish results only when the whole sample is complete
        with open(mcFile + ".tmp", "w") as mfh:
            mfh.write(mergedCountStr + "\n")
        os.replace(mcFile + ".tmp", mcFile)
        os.replace(rcFile + ".tmp", rcFile)
        os.replace(tbsFile + ".tmp", tbsFile)   # last: .tbs is the marker that the sample is complete
        logging.info(f"collapsing contig {sampleName} done")
        os.system("rm -rf %s" % sampleDir)
        return 1 
    except Exception as e:
        print(f'ERROR: sample {sampleName} FAILED: {e}')
        traceback.print_exc()
        logging.error(f"sample {sampleName} FAILED: {e}")
        os.system(f"rm -rf {sampleDir} {tbsFile} {tbsFile}.tmp {rcFile} {rcFile}.tmp {mcFile} {mcFile}.tmp")
        with open(failFile, "w") as ffh:
            ffh.write(f"{stage}\t{str(e).replace(chr(10), ' ')[:500]}\n")
        return 0


def getTagList():
    print ("Collapsing tags across samples")
    
    markerTagToID =defaultdict(dict)
    markerLastAlleleID = {}
    useExistTag = False
    if (args.tagFasta != None):
        useExistTag = True
        for seq_record in SeqIO.parse(args.tagFasta, "fasta"):
            (marker, alleleID) = seq_record.id.split("#") 
            markerTagToID[marker][str(seq_record.seq)] = alleleID

            tmpID = int(alleleID)
            if ((marker not in markerLastAlleleID) or (tmpID > markerLastAlleleID[marker])):
                markerLastAlleleID[marker]= tmpID


    #collapse tags across samples
    # get sample and treat count for each unique sequence tag
    tagToReadCount = {}
    markerTotalLen = {}
    markerSeqStrcount = {}
    markerNTags = {}   # sample-level tags skipped because they contain N

    for marker in markerList:
        markerTotalLen[marker]=0
        markerSeqStrcount[marker]=0
        markerNTags[marker]=0

    nUsed = 0
    for sampleName in sampleList:
        if (sampleName not in qcPass):
            continue
        nUsed += 1
        with open(f"{tagBySampleDir}/{sampleName}.tbs") as f:
            for line in f:
                [sss, marker, seqStr, copyNumber] = line.split()
                copyNumber = int(copyNumber)

                markerTotalLen[marker] += len(seqStr)
                markerSeqStrcount[marker] +=1

                if ('N' in seqStr):
                    markerNTags[marker] += 1
                    continue

                if (marker not in tagToReadCount):
                    tagToReadCount[marker] = {}
                if (seqStr not in tagToReadCount[marker]):
                    tagToReadCount[marker][seqStr] = [1, copyNumber]
                else:
                    tagToReadCount[marker][seqStr][0] += 1
                    tagToReadCount[marker][seqStr][1] += copyNumber
    print(f"Samples used in step 2: {nUsed}")
    sumFh = open(f"{resultDir}/step2_filter_summary.txt", "w")
    sumFh.write("marker\tunique_tags\tsample_tags_with_N_skipped\tmin_length\tdropped_too_short\tdropped_low_reads(-q)\tdropped_low_samples(-c)\tdropped_over_max_haplotypes(-m)\tdropped_not_in_tagFasta\tkept\n")
    dropFh = open(f"{resultDir}/step2_dropped_alleles.txt", "w")
    dropFh.write("# tags seen in >=2 samples that were dropped in step 2 (tags in only 1 sample are counted in step2_filter_summary.txt but not listed)\nmarker\treason\tn_samples\tn_reads\tsequence\n")

    #write the results to one file per marker, reverse sorted by sample count per sequence tag
    for marker in markerList:
        markerMinLen = 0
        if (markerSeqStrcount[marker]>0):
            markerMinLen = int(markerTotalLen[marker]/markerSeqStrcount[marker]/haplotypeAvgToLengthRatio)
        dropCount = {"too_short":0, "low_reads":0, "low_samples":0, "max_haplotypes":0, "not_in_tagFasta":0}
        keptCount = 0
        if os.path.isfile(f"{markerDir}/{marker}.firstpass"):
            os.remove(f"{markerDir}/{marker}.firstpass")   # no stale result from an earlier run with other parameters
        def dropAllele(reason, seqStr, duelCount):
            dropCount[reason] += 1
            if (duelCount[0] >= 2):
                dropFh.write(f"{marker}\t{reason}\t{duelCount[0]}\t{duelCount[1]}\t{seqStr}\n")

        if (marker in tagToReadCount):
            tagId=0
            firstPassFile = f"{markerDir}/{marker}.firstpass"
            tagTableFh = open(firstPassFile, "w")

            if (args.novelTag == 1):
                tagId = 100000
            elif ((args.novelTag == 2) and (marker in markerLastAlleleID)):
                tagId = markerLastAlleleID[marker]

            tagCount =0 
            #duelCount: each seqstr has two counts stored as a list: by r by sample and by reads
            for (seqStr, duelCount) in sorted(tagToReadCount[marker].items(), key=lambda x: x[1][0], reverse=True):
                
                if (len(seqStr) < markerMinLen):
                    dropAllele("too_short", seqStr, duelCount)
                    continue
                
                if (duelCount[1] <args.minReadsPerHaplotype):
                    dropAllele("low_reads", seqStr, duelCount)
                    continue

                if (duelCount[0] < args.minSamplePerHaplotype):
                    dropAllele("low_samples", seqStr, duelCount)
                elif (tagCount >= args.maxHaplotypeInPopulation):
                    dropAllele("max_haplotypes", seqStr, duelCount)
                else:
                    if (useExistTag):
                        if seqStr in markerTagToID[marker]:
                            myTagID= markerTagToID[marker][seqStr]
                        elif (args.novelTag >0):
                            tagId = tagId +1
                            myTagID= tagId
                        else:
                            # rejected by the catalogue: must NOT use up one of the -m slots
                            dropAllele("not_in_tagFasta", seqStr, duelCount)
                            continue
                    else:
                        tagId = tagId +1
                        myTagID= tagId
                    tagCount += 1
                    keptCount += 1
                    tagTableFh.write(f"{myTagID}\t{seqStr}\t{duelCount[0]}\t{duelCount[1]}\n");      
                    
            tagTableFh.close()
        sumFh.write(f"{marker}\t{len(tagToReadCount.get(marker, {}))}\t{markerNTags[marker]}\t{markerMinLen}\t{dropCount['too_short']}\t{dropCount['low_reads']}\t{dropCount['low_samples']}\t{dropCount['max_haplotypes']}\t{dropCount['not_in_tagFasta']}\t{keptCount}\n")
    sumFh.close()
    dropFh.close()
    tagToReadCount.clear()
    

def callHapGenotypes():
    print ("Call Genotypes")
    #collect all valid haplotype alleles with their ID
    seqTagToId = {}
    GTMatrix = {}
    for marker in markerList:
        GTMatrix[marker] = {}
        if (os.path.isfile(f"{markerDir}/{marker}.firstpass")):
            with open(f"{markerDir}/{marker}.firstpass", 'r') as ms:
                for line in ms:
                    [tagId, seqStr, sampleNumber, copyNumber]  = line.split()
                    if marker not in seqTagToId:
                        seqTagToId[marker] = {}
                    seqTagToId[marker][seqStr] = int(tagId)
                ms.close()

    #get genotypes matrix
    for sampl in sampleList:
        if (sampl in qcPass) and (os.path.isfile(f"{tagBySampleDir}/{sampl}.tbs")):
            markerTagIDToReadCount = {}
            with open(f"{tagBySampleDir}/{sampl}.tbs", 'r') as sfh:
                for line in sfh:
                    [sss, marker, seqStr, copyNumber]  = line.split()
                    copyNumber = int(copyNumber)
                    if ((marker in seqTagToId) and (seqStr in seqTagToId[marker])):
                        alleleId = seqTagToId[marker][seqStr]
                        if (marker not in markerTagIDToReadCount):
                            markerTagIDToReadCount[marker] = {}
                        if (alleleId in markerTagIDToReadCount[marker]):
                            markerTagIDToReadCount[marker][alleleId] += copyNumber
                        else:
                            markerTagIDToReadCount[marker][alleleId] = copyNumber
                sfh.close()
                ## within the sample, get top two allele per marker
                for marker in markerTagIDToReadCount:
                    sorted_alleles = sorted(markerTagIDToReadCount[marker].items(), key=lambda x: x[1], reverse=True)
                    alleleCounter=0
                    for (alleleid, copies) in sorted_alleles:
                        if (alleleCounter < args.ploidy):
                            alleleCounter +=1
                            if (sampl in GTMatrix[marker]):
                                GTMatrix[marker][sampl].append((alleleid, copies))
                            else:
                                GTMatrix[marker][sampl] = [(alleleid, copies) ]

    #output matrix
    gtfh = open(HapGTFile, "w")
    gtfh.write ("Locus\tHaplotypes\t")
    gtfh.write ("\t".join(sampleList))
    gtfh.write ("\n")


    idToSeq = {}
    for marker in seqTagToId:
        idToSeq[marker] = {aid: sq for sq, aid in seqTagToId[marker].items()}
    dropFh = open(f"{resultDir}/step3_dropped_alleles.txt", "w")
    dropFh.write("marker\treason\tallele_id\tallele_freq\tsequence\n")
    sumFh = open(f"{resultDir}/step3_marker_summary.txt", "w")
    sumFh.write("marker\tsamples_with_data\talleles_before_maf\talleles_kept\tdropped_by_maf(-a)\tsamples_with_allele_removed_by_maf\n")
    outputMarkerList = []
    outputGT = {}
    markerToFinalAllele = {}
    for marker in markerList:
        if (marker not in GTMatrix):
            continue
        outputGT[marker] = {}
        markerToFinalAllele[marker] = []
        #gather allele frq, and only keep allele with maf > args.maf
        alleleFrq = {} ## store allele frequency for 
        total = 0   ## total number of genotyped gametes in the population for this marker, for calculate allele frequency
        keptAlleles = {}  ## next block of code calculate allele frq for each allele, only allele above threshold are in keptallelels
        for sampl in sampleList:
            if (sampl in GTMatrix[marker]):
                alleles = GTMatrix[marker][sampl]
                total += args.ploidy
                if (len(alleles) == 1):
                    (alleleid, copyNumber) = alleles[0]
                    if (alleleid in alleleFrq):
                        alleleFrq[alleleid] +=args.ploidy
                    else:
                        alleleFrq[alleleid] = args.ploidy               
                else:
                    alleleCounter=0
                    for (alleleid, copies) in alleles:
                        alleleCounter+=1
                        if (alleleid in alleleFrq):
                            alleleFrq[alleleid] +=1
                        else:
                            alleleFrq[alleleid] =1


        if (total==0):
            pass  ## used to be continue 

        nDroppedMaf = 0
        if (total>0):         
            for aid, copyNumber in alleleFrq.items():
                frq = copyNumber/total
                if (frq > args.maf):
                    keptAlleles[aid] = 1
                else:
                    nDroppedMaf += 1
                    dropFh.write(f"{marker}\tmaf\t{aid}\t{frq:.4f}\t{idToSeq.get(marker, {}).get(aid, 'NA')}\n")
        nSamplesRemoved = sum(1 for sampl in sampleList if (sampl in GTMatrix[marker]) and any(aid not in keptAlleles for (aid, cp) in GTMatrix[marker][sampl]))
        sumFh.write(f"{marker}\t{len(GTMatrix[marker])}\t{len(alleleFrq)}\t{len(keptAlleles)}\t{nDroppedMaf}\t{nSamplesRemoved}\n")


        if (len(keptAlleles) == 0):
            pass  ## used to be continue 

        # write marker output, only use keptAlleles
        gtline = ""
        alleleFrq = {}
        total = 0 

        #gather allele frq
        for sampl in sampleList:
            if (sampl in GTMatrix[marker]):             
                alleles = GTMatrix[marker][sampl]
                total += args.ploidy
                alleleCounter=0
                gtline_p1 = []
                gtline_p2 = []
                for (alleleid, copies) in alleles:
                    if (alleleid in keptAlleles):
                        alleleCounter += 1
                        gtline_p1.append(str(alleleid))
                        gtline_p2.append(str(copies))

                if (len(gtline_p1) == 0):
                    gtline+="\t./.:0"
                elif (len(gtline_p1) == 1):
                    if (gtline_p1[0] in alleleFrq):
                        alleleFrq[gtline_p1[0]] +=args.ploidy
                    else:
                        alleleFrq[gtline_p1[0]] =args.ploidy
                    if (args.ploidy==2):
                        gtline+= f"\t{gtline_p1[0]}/{gtline_p1[0]}:{gtline_p2[0]}"
                        outputGT[marker][sampl] = f"{gtline_p1[0]}|{gtline_p1[0]}"
                    else:
                        gtline+=f"\t{gtline_p1[0]}:{gtline_p2[0]}"
                        outputGT[marker][sampl] = f"{gtline_p1[0]}"
                else:
                    for alleleid in gtline_p1:
                        if (alleleid in alleleFrq):
                            alleleFrq[alleleid] +=1
                        else:
                            alleleFrq[alleleid] =1
                    p1 =  "/".join(gtline_p1)
                    p2 = ",".join(gtline_p2)
                    gtline+= f"\t{p1}:{p2}"
                    outputGT[marker][sampl] = p1.replace("/", "|")
            else:
                gtline += "\t./.:0"

        frqline = ""
        if (total==0):
            pass #continue
        alleleFrqSorted = sorted(alleleFrq.items(), key=lambda x: x[1], reverse=True)
        for aaa in alleleFrqSorted:
            (aid, copyNumber) = aaa

            if (total>0):
                frq = copyNumber/total
            else:
                frq =0
            frqline += f"{aid}({frq:4.2f});"
            markerToFinalAllele[marker].append(aid)
        gtfh.write (f"{marker}\t{frqline}{gtline}\n")
        outputMarkerList.append(marker)
    gtfh.close()
    sumFh.close()
    dropFh.close()

    ## write haplotype to sample matrix
    hmFh = open (HapMatrixFile, "w")
    hmFh.write("\t")
    hmFh.write("\t".join(outputMarkerList))
    hmFh.write("\n")
    for sampl in sampleList:
        hmFh.write(sampl)
        for marker in outputMarkerList:
            if ((marker in outputGT) and (sampl in outputGT[marker] )):
                hmFh.write(f"\t{outputGT[marker][sampl]}")
            else:
                hmFh.write("\t.|.")
        hmFh.write("\n")
    hmFh.close()


    ## write a fasta file with all alleles, and a fasta file with only the top allele
    fastaFh = open (alleleFastaFile, "w")
    topFh = open (topAlleleFastaFile, "w")
    for marker in outputMarkerList:
        if marker in markerToFinalAllele:
            alleleToSeq = {}
            if (not os.path.isfile(f"{markerDir}/{marker}.firstpass") ):
                continue
            with open(f"{markerDir}/{marker}.firstpass", 'r') as ms:
                for line in ms:
                    [tagId, seqStr, sampleNumber, copyNumber]  = line.split()
                    alleleToSeq[tagId] =seqStr
            if (markerToFinalAllele[marker]):
                topAllele= markerToFinalAllele[marker][0]
                topFh.write(f">{marker}\n{alleleToSeq[topAllele]}\n")
                for allele in markerToFinalAllele[marker]:
                    fastaFh.write(f">{marker}#{allele}\n{alleleToSeq[allele]}\n")

    fastaFh.close()


def revcom(inputSeq):
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N':'N'} 
    seq = re.sub("\s", '', inputSeq.upper())
    seq = re.sub("[^ACGT]", 'N', seq)
    bases = list(seq[::-1]) 
    bases = [complement[base] for base in bases] 
    return ''.join(bases)

def checkApp(checkCommand):
    p = subprocess.Popen(f"which {checkCommand}", stdout=subprocess.PIPE, shell=True)
    res = p.stdout.readlines()
    p.stdout.close()

    if (len(res)> 0): 
        print (f"{checkCommand}: YES")
        return True
    else:
        print (f"{checkCommand}: NOT Available")
        return False



if __name__=="__main__":
    main()


