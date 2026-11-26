#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# imported modules
import copy
import os
import pandas as pd
import re

# own modules
from ExonSurfer.ensembl import ensembl, extractCanonical
from ExonSurfer.specificity import blast, offtargets, g_offtargets, annotate
from ExonSurfer.resources import resources
from ExonSurfer.primerDesign import chooseTarget, construct_cdna, designPrimers
from ExonSurfer.primerDesign import penalizePrimers, designConfig
from ExonSurfer.dimers import dimers

def CreatePrimers(gene, transcripts = "ALL", species = "homo_sapiens_masked",
                  release = 108, design_dict = designConfig.design_dict, 
                  path_out = ".", save_files = True, e_value = 0.8,
                  i_cutoff = 70, max_sep = 700, opt_prod_size = 200, NPRIMERS = 200, 
                  d_option = 1, min_3_overlap = 5, min_5_overlap = 6):
    """
    This function is the main function of the pipeline. It takes a gene name and
    a transcript name and returns a list of primers.
    Args:
        gene [in] (str)        Gene name
        transcripts [in] (str) Transcript name or ALL
        species [in] (str)     Species for the data (human, mus_musculus or 
                                                      rattus_novegicus)
        release [in] (str)     Ensembl release number. Change with caution
        design_dict [in] (d)   Dict with primer3 parameters
        path_out [in] (str)    Path to output direct
        d_option [in] (int)    1 for primers only on the junctions or "ALL"
        logresult [out] (str)  False if everything OK, str if design error
        blast_df [out] (df)    Dataframe with blast results
        final_df [out] (df)    Dataframe with primer design results
    """ 
    ###########################################################################
    #                        STEP 0: SANITIZE INPUTS                          #
    ########################################################################### 
    
    # 1. Handle Transcripts Input (String -> List)
    if transcripts != "ALL" and isinstance(transcripts, str):
        # Split by comma (,), semicolon (;), or whitespace (\s)
        # The regex r'[;,\s]+' means "one or more of these characters"
        transcripts = re.split(r'[;,]+', transcripts)
        
        # Remove empty strings (in case of trailing commas like "ID1, ID2,")
        transcripts = [t for t in transcripts if t]
        
        print(f"[-] Parsed transcripts: {transcripts}")
        
    ###########################################################################
    #                        STEP 1. RETRIEVE INFORMATION                     #
    ########################################################################### 
    # Construct transcripts dictionary
    print("Extracting ensemble info")
    # --- ONE CLEAN LINE ---
    data = resources.get_genome_data(species, release)
    try:
      gene_obj = ensembl.get_gene_by_symbol(gene, data)
    except:
      gene_obj = ensembl.get_gene_by_id(gene, data)

        
    d = ensembl.get_transcripts_dict(gene_obj, exclude_noncoding = False)
    
    cdna_d = ensembl.build_cdna_dict(data, gene_obj, resources.MASKED_SEQS(species))
    
    # Reverse transcripts list (it goes in reverse to importance)
    if transcripts != "ALL": 
        transcripts = sorted(transcripts)
    
    # If ALL transcripts are targeted and human species, get canonical
    if "homo_sapiens" in species: 
        canonical_t = extractCanonical.extract_canonical(gene_obj)
    else: 
        canonical_t = []
    
    # Put canonical transcript in the most important position
    if transcripts != "ALL" and canonical_t != [] and canonical_t in transcripts: 
        transcripts.remove(canonical_t)
        transcripts = [canonical_t] + transcripts
    
    # Set optimum junction length  
    opt_junc_len = design_dict["PRIMER_PRODUCT_SIZE_RANGE"][0][1]
    
    ###########################################################################
    #                           STEP 2: CHOOSE TARGET                         #
    ###########################################################################      
    junction = [0] # initialize for loop
    
    # Get best exonic junction
    print("Getting exon junction")
    junctions_d = chooseTarget.format_junctions(d, 
                                                transcripts, 
                                                opt_junc_len, 
                                                data, 
                                                canonical_t)
    
    if transcripts == "ALL" and canonical_t != []: 
        junction = chooseTarget.choose_canonical(junctions_d, canonical_t)

    else: 
        junction = chooseTarget.choose_target(d, 
                                            junctions_d, 
                                            transcripts, 
                                            canonical_t)
        
    print("Exon junctions: {}".format(junction))
    
    # Create dataframe for design
    cols = ("option", "junction", "junction_description", "forward", "reverse", 
            "amplicon_size", "forward_tm", "reverse_tm", "forward_gc", "reverse_gc", 
            "amplicon_tm", "pair_penalty")
    df = pd.DataFrame(columns = cols)
    
    # Check if one exon design
    if len(junctions_d) == 1 and "|" not in list(junctions_d.keys())[0]: 
        enum = 1
        i = 0
        WINDOW = 100
        target_len = 100 # random value to initialize
    else: 
        enum, i, WINDOW = False, False, False # random values
        
    # [CHANGE 1] Initialize variables here (around line 100, right before the 'while')
    c1, c2 = {}, {}
    base_design_dict = copy.deepcopy(design_dict)
    design_dict = copy.deepcopy(base_design_dict)
    fallback_note = ""

    if enum == 1:
        while i * WINDOW < target_len:
            target, index, elen = construct_cdna.construct_one_exon_cdna(resources.MASKED_SEQS(species),
                                                                         gene_obj,
                                                                         data,
                                                                         transcripts, i, WINDOW)
            num_primers = max(1, int(NPRIMERS / max(1, (len(target) / WINDOW))) * 2)
            design_dict["PRIMER_NUM_RETURN"] = num_primers

            if len(target) - 50 < index:
                index = int(len(target) / 2)
            c2 = designPrimers.call_primer3(target, index, design_dict, min_3_overlap,
                                            min_5_overlap, d_option, enum=1)
            if transcripts == "ALL":
                item = [ensembl.get_transcript_from_gene(gene_obj)[0].exons[0].exon_id,
                        "one exon"]
            else:
                item = [data.transcript_by_id(transcripts[0]).exons[0].exon_id,
                        "one exon"]
            df = designPrimers.report_one_exon_design(c2, elen, item, df)
            target_len = len(target)
            i += 1
    else:
        # Progressive fallback passes when strict user constraints yield 0 primers
        orig_junctions_d = copy.deepcopy(junctions_d)
        orig_junction = list(junction)

        passes = [("", d_option, min_3_overlap, min_5_overlap, copy.deepcopy(base_design_dict))]
        if d_option == 1 and (min_3_overlap > 3 or min_5_overlap > 3):
            passes.append((
                "[Relaxed: junction overlap 3/3]",
                1,
                min(3, min_3_overlap),
                min(3, min_5_overlap),
                copy.deepcopy(base_design_dict),
            ))
        if d_option == 1:
            passes.append((
                "[Relaxed: flanking junction allowed]",
                "ALL",
                min(3, min_3_overlap),
                min(3, min_5_overlap),
                copy.deepcopy(base_design_dict),
            ))
        wide_dict = copy.deepcopy(base_design_dict)
        if "PRIMER_MIN_TM" in wide_dict:
            wide_dict["PRIMER_MIN_TM"] = wide_dict["PRIMER_MIN_TM"] - 2
        if "PRIMER_MAX_TM" in wide_dict:
            wide_dict["PRIMER_MAX_TM"] = wide_dict["PRIMER_MAX_TM"] + 2
        if "PRIMER_PRODUCT_SIZE_RANGE" in wide_dict and wide_dict["PRIMER_PRODUCT_SIZE_RANGE"]:
            lo, hi = wide_dict["PRIMER_PRODUCT_SIZE_RANGE"][0]
            wide_dict["PRIMER_PRODUCT_SIZE_RANGE"] = [[max(60, lo - 50), hi + 50]]
        passes.append((
            "[Relaxed: Tm +/-2C & amplicon +/-50bp]",
            "ALL",
            min(3, min_3_overlap),
            min(3, min_5_overlap),
            wide_dict,
        ))

        for note, cur_d_opt, cur_min3, cur_min5, cur_dict in passes:
            junctions_d = copy.deepcopy(orig_junctions_d)
            junction = list(orig_junction)
            design_dict = cur_dict
            if note:
                print(f"[!] Retrying primer design with fallback: {note}")

            while len(junction) > 0 and df.empty:
                to_design = []
                for item in junction:
                    to_design += construct_cdna.construct_target_cdna(resources.MASKED_SEQS(species),
                                                                      gene_obj,
                                                                      data,
                                                                      transcripts,
                                                                      item)
                for tupla in to_design:
                    if cur_d_opt == 1:
                        num_primers = int(NPRIMERS / max(1, len(to_design)))
                    else:
                        num_primers = int(NPRIMERS / max(1, len(to_design) * 2))
                    if num_primers == 0:
                        num_primers = 1
                    design_dict["PRIMER_NUM_RETURN"] = num_primers

                    c1, c2 = designPrimers.call_primer3(tupla[0], tupla[1], design_dict,
                                                        cur_min3, cur_min5, cur_d_opt)
                    df = designPrimers.report_design(c1, c2, tupla[2], tupla[3],
                                                     tupla[4], df)

                if df.empty:
                    for item in junction:
                        junctions_d.pop(item[0], None)
                    if junctions_d:
                        junction = chooseTarget.choose_target(d,
                                                              junctions_d,
                                                              transcripts,
                                                              canonical_t)
                    else:
                        junction = []

            if not df.empty:
                fallback_note = note
                d_option = cur_d_opt
                if fallback_note:
                    print(f"[+] Fallback design succeeded: {fallback_note}")
                    df["junction_description"] = df["junction_description"].apply(
                        lambda s: f"{s} {fallback_note}".strip() if pd.notna(s) and str(s) else fallback_note
                    )
                break

    if df.shape[0] >= 1: # we designed primers
        
        # Calculate dimers
        df["dimers"] = df.apply(lambda row: dimers.get_max_comp(row["forward"],row["reverse"]),axis=1)
        # Filter dimers
        # --- FIX: Check if filter empties the dataframe ---
        df_filtered = df[df['dimers'] < 5]
        
        if df_filtered.empty:
            print("[!] Warning: All primers have high dimer scores (>= 5). Skipping dimer filter to proceed.")
            # No sobreescribimos df, nos quedamos con los originales aunque tengan dimeros
        else:
            df = df_filtered
        # --------------------------------------------------
        #Annotate pair number
        df["pair_num"] = ["Pair{}".format(x) for x in range(0, df.shape[0])]
    
        df = df.set_index('pair_num')
    
        #######################################################################
        #                       STEP 4:  BLAST AGAINST CDNA                   #
        #######################################################################          
        # Define three output files, with the same name as the gene and transcript
        if transcripts != "ALL": 
            t_string = "_".join(transcripts[:3])
        else: 
            t_string = transcripts
        
        DESIGN_OUT = os.path.join(path_out, 
                                  "{}_{}_design.txt".format(gene, t_string))
        BLAST_OUT = os.path.join(path_out, 
                                 "{}_{}_blast.txt".format(gene, t_string))
        GBLAST_OUT = os.path.join(path_out, 
                                  "{}_{}_gblast.txt".format(gene, t_string))
   
        # remove in case remaining from previous design
        for file in (DESIGN_OUT, BLAST_OUT): 
            if os.path.exists(file):
                os.remove(file)
    
        # Write blast input
        FASTA_F = resources.create_temp_fasta()
        resources.fillin_temp_fasta(df, FASTA_F)
        
        # Call blast
        blast_df = blast.run_blast_list(FASTA_F, BLAST_OUT, 
                                        resources.BLAST_DB(species), 
                                        species, i_cutoff, e_value)
        
        # Delete fasta file
        if os.path.exists(FASTA_F): os.remove(FASTA_F)
        
        # Filter blast results
        blast_df, df = blast.filter_big_blast(gene, blast_df, df)
        
        # Check blast results positions
        df = offtargets.check_specificity(blast_df, df, gene_obj.name, transcripts, max_sep)
        
        #######################################################################
        #                        STEP 5:  FILTER DATAFRAME                    #
        #######################################################################   
        final_df = penalizePrimers.penalize_final_output(df, transcripts, data)
        
        #######################################################################
        #                         STEP 6:  GENOMIC BLAST                      #
        #######################################################################           
        # Write genomic blast input
        resources.fillin_temp_fasta(final_df, FASTA_F)
        
        # Call genomic blast
        gblast_df = blast.run_blast_list(FASTA_F, GBLAST_OUT, 
                                         resources.BLAST_GENOMIC_DB(species), 
                                         species, i_cutoff, e_value, tomerge = False, 
                                         genomic = True)    
        # Filter big blast if needed
        gblast_df, final_df = blast.filter_big_gblast(gblast_df, final_df)
        
        # Delete fasta file
        if os.path.exists(FASTA_F): os.remove(FASTA_F)
        
        # Check blast results positions
        final_df = g_offtargets.check_genomic_specificity(gblast_df, final_df, max_sep)
        
        # Filter according to genomic specificity
        final_df = penalizePrimers.genomic_filter(final_df)

        #######################################################################
        #                      STEP 7: PREPARE FINAL RESULT                   #
        #######################################################################          
        # Make penalty score
        final_df = penalizePrimers.make_penalty_score(final_df)     
        
        # Annotate transcripts detected
        final_df = annotate.annotate_notdetected(final_df, cdna_d, gene_obj)
        
        # Annotate if there are off_targets or not
        final_df = annotate.show_off_targets(final_df, transcripts)
        
        # Remove files if necessary
        if save_files:
            final_df.to_csv(DESIGN_OUT, sep = "\t")
            blast_df.to_csv(BLAST_OUT, sep = "\t")
            gblast_df.to_csv(GBLAST_OUT, sep = "\t")
        else:
          if os.path.exists(BLAST_OUT):
            os.remove(BLAST_OUT)
        
        logresult = False # not empty
    
    else: 
        # extract c2/c1 reason safely
        if isinstance(c2, dict) and "PRIMER_PAIR_EXPLAIN" in c2:
            msg = c2["PRIMER_PAIR_EXPLAIN"].split(",")
        elif isinstance(c1, dict) and "PRIMER_PAIR_EXPLAIN" in c1:
            msg = c1["PRIMER_PAIR_EXPLAIN"].split(",")
        else:
            msg = ["no primers found across available junctions"]
        msg_f = [x for x in msg if "ok" not in x and "considered" not in x]
        no_ps = [x for x in msg_f if "product size" not in x]

        if len(msg_f) > 1 and no_ps:
            msg_f = no_ps[0]
        elif msg_f:
            msg_f = msg_f[0]
        else:
            msg_f = ", ".join(msg).strip() or "no primers found"
        
        final_df = None
        blast_df = None
        gblast_df = None
        logresult = "Main reason for design failure: {}".format(msg_f)
    #endifelse
        
    return blast_df, gblast_df, final_df, logresult
    
    
    
if __name__ == "__main__":
    CreatePrimers()
