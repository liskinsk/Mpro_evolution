#!/usr/bin/env python3

# diff between version 15th and 16th april is in the write_outputs() function and the the writing subs tsv file in main() - where this dynamically counts 1,2,3 or more substitutions dynamically instead of dumping all above three include one number
from sequences import Sequence, SeqCounter
from pyfaidx import Fasta, Faidx
from Bio.Seq import Seq
from Bio import SeqIO, BiopythonWarning
from datetime import datetime
from multiprocessing import Pool
from tqdm import tqdm
import time, re, argparse, os, warnings
# Constants
# Suppress the BiopythonWarning specifically
warnings.simplefilter('ignore', BiopythonWarning)

MPRO_AA_LEN = 306
MIN_COVERAGE_LEN = int(MPRO_AA_LEN)
MAX_X_ALLOWED = int(0.05 * MPRO_AA_LEN)
ERROR_LOG = "error_log.txt"

def parse_args():
    parser = argparse.ArgumentParser(description="Extract and analyze Mpro protein sequences with multiprocessing.")
    parser.add_argument("--input_fasta", required=True, help="Path to genome .fasta (requires .fai)")
    parser.add_argument("--reference_fasta", required=True, help="Path to reference Mpro protein sequence (FASTA)")
    parser.add_argument("--reference_nt_fasta", help="Optional reference coding DNA FASTA for synonymous calls in filtered_proteins.fasta")
    parser.add_argument("--output_dir", default="Mutminer_results", help="Parent directory for a fresh run, or existing run directory when resuming (default parent: Mutminer_results)")
    parser.add_argument('--coordinates', required=True, help='')
    parser.add_argument("--batch_size", type=int, default=100000, help="Number of sequences per batch (default=100000)")
    parser.add_argument("--resume_from", type=int, default=0, help="Batch index to resume from (default=0, meaning start from beginning)")
    parser.add_argument("--search_width", type=int, default=200, help='Search extension on each side, in codons (1 codon = 3 nucleotides).')
    parser.add_argument("--mut_sets", type=bool, default=False, help='Reserved for co-mutation analysis in a future version.')
    parser.add_argument("--co_mut_ref", type=str, default='', help='this can only be used if --mut_sets is true')
    parser.add_argument('--is_only_one_protein', '--is_only_one_protien', type=bool, default=False, help='Set to True for single-protein analysis. By default, the first protein is the comparison region.')
    return parser.parse_args()

def ensure_fai_exists(fasta_path):
    fai_path = fasta_path + ".fai"
    if not os.path.exists(fai_path):
        print(f".fai index not found for {fasta_path}")
        print("Creating index now (this may take a while)...")
        Faidx(fasta_path)
        print("Index created.")
    return Fasta(fasta_path)

def translate_region(nt_seq):#not currently being used
    try:
        return str(Seq(nt_seq).translate(to_stop=False))
    except Exception:
        return None

def compare_to_ref(ref_list, extention, alternating_list_of_nums, seq_instance):
    for i in range(len(seq_instance.best_protein_frame)):    
        full_seq = seq_instance.best_protein_frame[i]
        good_seq = full_seq
        ref = ref_list[i].upper()
        good_subs_list=  list([None]*len(ref)*2)
        good_loc_list = None

        for placement in alternating_list_of_nums:
            try:    
                seq = full_seq[extention+placement:extention+placement+len(ref)]
                sub_list = []
                sub_location_list = []
                for i in range(len(ref)):
                    if seq[i] != ref[i] and seq[i] != 'X':
                        #print(i) ***this needs the movement
                        sub_list.append(f"{ref[i]}{i+1}{seq[i]}")
                        sub_location_list.append(i+1)
                if len(sub_list) <= len(good_subs_list):
                    good_subs_list = sub_list 
                    good_seq = seq
                    good_loc_list = sub_location_list
                    prot_cord = (extention+placement, extention+placement+len(ref))
                if len(good_subs_list) <= 6: #this is for optimization might need to be changed
                    break
            except:
                raise ValueError('comp to ref')
        seq_instance.def_parced_seq(good_seq)
        seq_instance.def_subs_list(good_subs_list)
        seq_instance.def_prot_cords(prot_cord)
        seq_instance.def_loc_list(good_loc_list)
    return

# def process_file(fai_var, ref_seq):
    
#     pass

def process_batch(seq_instance, ref_seq_list, extention_width, alternating_list_of_nums, sub_counter):
    results = []
    errors = []
    
    error_code = 0
    try:
        translate_best_frame(seq_instance, ref_seq_list, 259, None, extention_width)
        for i in range(len(seq_instance.best_protein_frame)):
            protein = seq_instance.best_protein_frame[i]
            if not protein:
                errors.append((seq_instance.id, "translation error or did not fit a frame"))
                break
        compare_to_ref(ref_seq_list, extention_width, alternating_list_of_nums, seq_instance)
        find_nulc(seq_instance) 
        find_nulc_substiutions(seq_instance)
        seq_instance.set_bad_tag()
        sub_counter.set_pair_wise_no_bad(seq_instance)
        sub_counter.set_pair_wise_w_bad(seq_instance)
        sub_counter.set_master_no_bad(seq_instance)
        sub_counter.set_master_w_bad(seq_instance)
    except Exception as e:
            errors.append((seq_instance.id, str(e)))

    return seq_instance, errors, sub_counter
def find_nulc(seq_instance): 
    for i in range(len(seq_instance.names)):
        try:
            prot_cord = seq_instance.prot_corrdinates[i]
            start_cord = prot_cord[0]*3
            end_cord = prot_cord[1]*3
            extracted_nucl = seq_instance.nt_seqs[i][start_cord+seq_instance.best_frame_coord[i]: end_cord+seq_instance.best_frame_coord[i]+1] #the plus one is so that the last num is included
            seq_instance.def_extract_nucl(extracted_nucl)
        except Exception as e:
            print(f'Could not extract the nucleotide region: {e}')

def find_nulc_substiutions(seq_instance):
    for i in range(len(seq_instance.names)):
        nucl_seq = seq_instance.parced_nucl_seq[i]
        subitution_locations = seq_instance.mut_loc_list[i]
        codons = []
        for x in range(len(subitution_locations)):
            nulc_sub_location = (subitution_locations[x]-1)*3 #this will be the starting nucl location of the nucl_seq str codon
            codon = nucl_seq[nulc_sub_location:nulc_sub_location+3]
            codons.append(codon)
        seq_instance.def_codons_at_subs(codons)



def synonymous_mutations(observed_nt, observed_aa, reference_nt, reference_aa):
    mutations = []
    observed_nt = observed_nt.upper()
    for index, (observed, reference) in enumerate(zip(observed_aa, reference_aa)):
        start = index * 3
        codon = observed_nt[start:start + 3]
        ref_codon = reference_nt[start:start + 3]
        if (observed == reference and len(codon) == 3
                and codon != ref_codon and set(codon) <= set("ACGT")):
            mutations.append(f"{reference}{index + 1}{reference}({ref_codon}>{codon})")
    return mutations


def write_outputs(list_of_seq_instance, out_fasta, reference_cds=None):
    
        with open(out_fasta, "a") as fasta_out:
            for seq_instance in list_of_seq_instance:
                results = (seq_instance.names, seq_instance.parced_seq, seq_instance.subitutions)
                mut_locs = seq_instance.mut_loc_list 
                codons_at_subs = seq_instance.codons_at_subs
                is_flagged = seq_instance.bad_tag
                if results[1]== []:
                    continue 
                protein_list = []
                fasta_out.write(f'>{seq_instance.id}|||')
                for x in range(len(results[1])):    
                    protein = results[1][x].replace("\n", "")  # ensure single-line output
                    protein_list.append(protein)
                    n = len(results[2][x])
                    if results[2][x] != []:
                        key = ",".join(results[2][x]) 
                    else:
                        key = "(none)"
                    fasta_out.write(f"{results[0][x]}|subs={n}|mutations={key}|flag={is_flagged[x]}|")
                    if reference_cds is not None:
                        ref_nt, ref_aa = reference_cds[x]
                        syn = synonymous_mutations(seq_instance.parced_nucl_seq[x], protein, ref_nt, ref_aa)
                        fasta_out.write(f"syn_count={len(syn)}|syn_mutations={','.join(syn) or '(none)'}|")
                    
                fasta_out.write('!!')
                for x in range(len(results[1])):
                    if mut_locs[x] == []:
                        fasta_out.write('mutant codons=N/A|')
                    else:                   
                        mutation_and_codon = []
                        for i in range(len(mut_locs[x])):
                            try:
                                mut_num = mut_locs[x][i]
                                codon = codons_at_subs[x][i]
                                mutation_and_codon.append(f'{mut_num}: {codon}')
                            except Exception as e:
                                pass #the only errors that appear are from things already caught
                            
                        fasta_out.write(f'mutant codons={','.join(mutation_and_codon)}|')
                fasta_out.write('\n')
                fasta_out.write(f'{'|'.join(protein_list)}\n')
            
def alternating_num_sequence(stop):
    sequence = [0]
    for n in range(1, stop + 1):
        sequence.extend([n, -n])
    return sequence

def write_error_log(errors, log_path):
    with open(log_path, "a") as err_out:
        for seq_id, err in errors:
            err_out.write(f"{seq_id}\t{err}\n")

def translate_best_frame(seq_instance, ref_protein_list, min_aa_len, stop_codon_threshold, width_extention):
    for i in range(len(seq_instance.nt_seqs)):
        nt_seq = seq_instance.nt_seqs[i]
        ref_protein = ref_protein_list[i]
        best_in_frame_protein = None
        best_subs = len(ref_protein) + 1
        saved_stops = 10000
        nt_frame = None
        for frame in range(3):
            translated = str(Seq(nt_seq[frame:]).translate(to_stop=False))
            stops = translated.count('*')
            if stops < saved_stops: #neend to set a higher thershold
                saved_stops = stops
                best_in_frame_protein = translated
                nt_frame = frame 
                if saved_stops <= 1:
                    break
        seq_instance.set_best_protein_frame(best_in_frame_protein)
        seq_instance.set_best_frame_coord(nt_frame)
        
    return 


def parse_coordinates_file(path):
    coords = [[],[],[]]
    with open(path) as f:
        for line in f:
            if line.strip():
                parts = line.strip().split()
                if len(parts) != 3:
                    raise ValueError(f"Invalid coordinate line: {line}")
                coords[0].append(parts[0])
                coords[1].append(int(parts[1]))
                coords[2].append(int(parts[2]))
        if len(coords[0]) != len(coords[1]):
            raise ValueError('this aint right') 
    return coords



def load_reference_cds(path, reference_proteins, region_names):
    records = list(SeqIO.parse(path, "fasta"))
    if len(records) != len(reference_proteins) or len(records) != len(region_names):
        raise ValueError("Reference coding DNA, protein FASTA, and coordinates must have the same number of regions.")
    reference_cds = []
    for record, protein, name in zip(records, reference_proteins, region_names):
        nt = str(record.seq).upper()
        protein = protein.upper()
        if len(nt) != 3 * len(protein) or set(nt) - set("ACGT") or str(Seq(nt).translate()) != protein:
            raise ValueError(f"Reference coding DNA for {name} must contain one unambiguous codon per amino acid and translate to its reference protein.")
        reference_cds.append((nt, protein))
    return reference_cds


def main():
    start_time_setup = time.perf_counter() 
    args = parse_args()
    if args.resume_from == 0:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
        args.output_dir = os.path.join(args.output_dir, f"run_{timestamp}")
        os.makedirs(args.output_dir)
    elif not os.path.isfile(os.path.join(args.output_dir, "filtered_proteins.fasta")):
        raise ValueError("--output_dir must point to an existing run directory when resuming.")

    fasta = ensure_fai_exists(args.input_fasta)
    ref_records = list(SeqIO.parse(args.reference_fasta, "fasta"))
    ref_seq_list = []
    for record in ref_records:
        ref = str(record.seq)
        ref_seq_list.append(ref)
    all_ids = list(fasta.keys()) 
    len_of_all_ids = len(all_ids)
    extention_width= args.search_width 
    coord = parse_coordinates_file(args.coordinates)
    names = coord[0]
    reference_cds = None
    if args.reference_nt_fasta is not None:
        reference_cds = load_reference_cds(args.reference_nt_fasta, ref_seq_list, names)
    start_pos = coord[1]
    end_pos = coord[2] #need to come from file and be a list
    
    num_of_sites = len(end_pos) #this will need to turn into num of lines in corrnate file

    #type of file
    if_only_one = args.is_only_one_protein

    # Output files
    fasta_out = os.path.join(args.output_dir, "filtered_proteins.fasta")
    log_out = os.path.join(args.output_dir, ERROR_LOG)
    #subs_out = os.path.join(args.output_dir, "substitution_counts.tsv")
    #muts_out = os.path.join(args.output_dir, "unique_mutation_sets.tsv")
    times_out = os.path.join(args.output_dir, 'times_output.txt')
    # Only clear output files if starting from batch 0
    if args.resume_from == 0:
        open(fasta_out, "w").close()
        open(log_out, "w").close()

    
    master_sub_counter = SeqCounter(num_of_sites)

    alternating_list_of_nums = alternating_num_sequence(extention_width)
    writing_time = []
    reading_time = []
    processing_time = []
    start_up_time = 0

    if len(ref_seq_list) != num_of_sites: 
        raise ValueError('The number of reference sequences must match the number of rows in the coordinates file.')

    total_batches = (len_of_all_ids + args.batch_size - 1) // args.batch_size 
    print(f"Total sequences: {len_of_all_ids}") 
    print(f"Batch size: {args.batch_size}")
    print(f"Resuming from batch index: {args.resume_from} of {total_batches}")
    
    end_time_set_up = time.perf_counter()
    start_up_time = end_time_set_up - start_time_setup 
     
    for i in tqdm(range(args.resume_from, total_batches), desc="Processing batches"):
        start_time_read = time.perf_counter()
        sub_counter = [SeqCounter(num_of_sites) for _ in range(args.batch_size)]
        seq_instance_list = [Sequence]*args.batch_size        
        for x in range(args.batch_size):
            try:
                var = x+(i*args.batch_size)
                if i == total_batches-1 and var > len_of_all_ids:
                    seq_instance_list.pop()
                id = all_ids[var]
                list_of_seqs = []
                for y in range(num_of_sites):
                    code = fasta[id][start_pos[y]-(extention_width*3):end_pos[y]+(extention_width*3) + 1].seq
                    list_of_seqs.append(code)
                seq = Sequence(id, list_of_seqs, num_of_sites, names)
                seq_instance_list[x] = seq
                
            except Exception as e:
                pass#raise ValueError(f'there was an issue at {e}')
        if i == total_batches-1:
            seq_instance_list.pop()
            sub_counter.pop()
        end_time_read = time.perf_counter()
        e_time_read = end_time_read-start_time_read
        reading_time.append(e_time_read)
        start_time_process = time.perf_counter()
        len_of_batch = len(seq_instance_list)
        with Pool() as pool:
            results = pool.starmap(process_batch, [(seq_instance_list[i], ref_seq_list, extention_width, alternating_list_of_nums, sub_counter[i]) for i in range(len(seq_instance_list))])
        #results, errors = process_batch(seq_instance_list, ref_seq, extention_width, alternating_list_of_nums)
        
        all_seq_lists = [Sequence]*len_of_batch
        all_errors = []
        

        for i in range(len(results)):
            seq = results[i][0]
            error_list = results[i][1]
            
            all_seq_lists[i] = seq
            all_errors.extend(error_list)
              # or handle counter logic as needed

        seq_instance_list = all_seq_lists
        errors = all_errors
        

        for i in range(len(results)):
            sub_counter = results[i][2]
            for x in range(len(sub_counter.pair_wise_counters_w_bad)):
                master_sub_counter.pair_wise_counters_w_bad[x] += sub_counter.pair_wise_counters_w_bad[x]
                master_sub_counter.pair_wise_counters_no_bad[x] += sub_counter.pair_wise_counters_no_bad[x]
            master_sub_counter.master_counter_w_bad.update(sub_counter.master_counter_w_bad)
            master_sub_counter.master_counter_no_bad.update(sub_counter.master_counter_no_bad)

        end_time_process = time.perf_counter()
        e_time_process = end_time_process-start_time_process
        processing_time.append(e_time_process)
        start_time_write = time.perf_counter()
        
        write_outputs(seq_instance_list, fasta_out, reference_cds)
        write_error_log(errors, log_out)
        
        stop_time_write = time.perf_counter()
        e_time_write = stop_time_write-start_time_write
        writing_time.append(e_time_write)
    start_time_dftd = time.perf_counter()
    
    
   

    
    with open(os.path.join(args.output_dir, f"unique_mutation_sets_pairs_w_bad.tsv"), "w") as us:
        for i in range(num_of_sites):
            if i == 0:
                continue
            us.write(f'pair_wise_w_{names[0]}_{names[i]}\n')
            us.write("substitution_set\tfrequency\n")
            for k, v in sorted(master_sub_counter.pair_wise_counters_w_bad[i].items(), key=lambda x: -x[1]):
                us.write(f"{k}\t{v}\n")
            us.write('\n-----------------------------------------------------------------------\n')
    
    if if_only_one ==False:
        with open(os.path.join(args.output_dir, f"unique_mutation_sets_pairs.tsv"), "w") as us:
            for i in range(num_of_sites):
                if i == 0:
                    continue
                us.write(f'pair_wise_w_{names[0]}_{names[i]}\n')
                us.write("substitution_set\tfrequency\n")
                for k, v in sorted(master_sub_counter.pair_wise_counters_no_bad[i].items(), key=lambda x: -x[1]):
                    us.write(f"{k}\t{v}\n")
                us.write('\n-----------------------------------------------------------------------\n')
        
    
    with open(os.path.join(args.output_dir, f'master_mut_sets_w_bad.tsv'), 'w') as ms:
        for set, freq in sorted(master_sub_counter.master_counter_w_bad.items(), key=lambda x: -x[1]):
            ms.write(f'{set}\t{freq}\n')
    
    with open(os.path.join(args.output_dir, f'master_mut_sets.tsv'), 'w') as ms:
        for set, freq in sorted(master_sub_counter.master_counter_no_bad.items(), key=lambda x: -x[1]):
            ms.write(f'{set}\t{freq}\n')

    print("Finished processing.")
    print(f"Filtered sequences written to: {fasta_out}")
    print(f"Summary TSV files written to: ")
    print(f"Error log written to: {log_out}")
    end_time_dftd = time.perf_counter()
    e_dftd = end_time_dftd-start_time_dftd

    with open(times_out, 'w') as times:
            times.write(f'it took {start_up_time:.4f} sec of start up time\n')
            times.write(f'it took on avg {(sum(reading_time)/len(reading_time)):.4f} sec to read\n')
            times.write(f'it took on avg {(sum(processing_time)/len(processing_time)):.4f} sec to process\n')
            times.write(f'it took on avg {(sum(writing_time)/len(writing_time)):.4f} sec to process\n')
            times.write(f'it took {e_dftd:.4f} sec to finish the end')


if __name__ == "__main__":
    main()
