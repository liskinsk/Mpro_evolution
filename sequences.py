from collections import Counter

class Sequence:
    def __init__(self, id, nt_seqs ,num_of_sites, names):
        self.id = id
        self.number_of_sites = num_of_sites
        self.nt_seqs = nt_seqs
        self.parced_nucl_seq = []
        self.mut_loc_list = []
        self.best_protein_frame = []
        self.codons_at_subs = []
        self.best_frame_coord = []
        self.names = names
        self.parced_seq = []
        self.prot_corrdinates = []
        self.insert_del_mem = []
        self.subitutions = []
        self.bad_tag = [None for _ in range(num_of_sites)]
        self.dict_name_mut = {}
    def def_parced_seq(self, seq):
        self.parced_seq.append(seq)
    def def_subs_list(self, subs):
        self.subitutions.append(subs)
    def set_best_protein_frame(self, protein):
        self.best_protein_frame.append(protein)
    def set_parced_seq(self, parced_seq):
        self.parced_seq.append(parced_seq)
    def def_prot_cords(self, cords):
        self.prot_corrdinates.append(cords)
    def def_extract_nucl(self, nulc_seq):
        self.parced_nucl_seq.append(nulc_seq)
    def def_loc_list(self, locations):
        self.mut_loc_list.append(locations)
    def def_codons_at_subs(self, codons):
        self.codons_at_subs.append(codons)
    def set_best_frame_coord(self, frame_cord):
        self.best_frame_coord.append(frame_cord)
    def set_bad_tag(self, percent_of_x=0.01):#this was at 5 percent and SS was using 1 percent so i switched it
        for i in range(len(self.names)):
            if i == 0:    
                max_x_allowed = len(self.parced_seq[i])*percent_of_x
                number_of_x = self.parced_seq[i].count('X')
                if number_of_x > max_x_allowed or self.parced_seq.count('*')>0:
                    self.bad_tag[i]= 'bad'
                else:
                    self.bad_tag[i] = 'good'
            else:
                if 'X' in self.parced_seq[i] or self.parced_seq.count('*')>0:
                    self.bad_tag[i]= 'bad'
                else:
                    self.bad_tag[i] = 'good'
   
    def add_to_ins_del(self, gap_to_remember):
        pass #find a way to test for gaps
    
    def check_len_of_list(self):
        if len(self.seqs) != self.number_of_sites:
            return True
        else:
            return False
    # def make_dict_names_muts(self):
    #     list_of_outputs = []
    #     for i in range(len(self.names)):
    #         key = ",".join(sorted(self.subitutions[i])) if self.subitutions[i] else "(none)"
    #         name = self.names[i]
    #         list_of_outputs.append(f'{name}|subs={subs}\t')
    #     return ''.join(list_of_outputs)
    
    def similar_subs_counter(self):
        all_but_ref = self.subitutions.pop(0)
        set_of_muts = set(all_but_ref)
        if len(all_but_ref) == len(set_of_muts):
            return 'all mutations are unique'
         



    def __str__(self):
        return f'{self.id}'
    def __repr__(self):
        return f'Sequence({self.id}, {self.seq})'

class SeqCounter:
    def __init__(self, num_of_entrys):
        self.list_of_counters = [Counter() for _ in range(num_of_entrys)]
        self.pair_wise_counters_w_bad = [Counter() for _ in range(num_of_entrys)]
        self.pair_wise_counters_no_bad = [Counter() for _ in range(num_of_entrys)]
        self.master_counter_w_bad = Counter()
        self.master_counter_no_bad = Counter() 
    def __add__(self):
        pass

    def set_pair_wise_no_bad(self, seq_instance):
        #list_of_pair_wise = []
        for i in range(len(seq_instance.names)):
            if i == 0:
                if 'bad' == seq_instance.bad_tag[i]:
                    break
                #list_of_pair_wise[i] = (f'{seq_instance.names[i]} is the protein that will be compared against the rest')
                name_of_comp = seq_instance.names[i]
                if seq_instance.subitutions[i]== []:
                    comp_sub = 'None'
                else:
                    comp_sub = ','.join(seq_instance.subitutions[i])
                continue
            else:
                if 'bad' == seq_instance.bad_tag[i]:
                    continue
                if seq_instance.subitutions[i] == []:
                    comped_sub = 'None'
                else:
                    comped_sub = ','.join(seq_instance.subitutions[i])
                mut_comp = f'{name_of_comp}={comp_sub} | {seq_instance.names[i]}={comped_sub}'
                self.pair_wise_counters_no_bad[i][mut_comp] += 1

    def set_master_w_bad(self, seq_instance):
        full_subs = []
        for i in range(len(seq_instance.names)):
            if seq_instance.subitutions[i]== []:
                sub = 'None'
            else:
                sub = ','.join(seq_instance.subitutions[i])
            subs_info = f'{seq_instance.names[i]}_sub={sub}'
            full_subs.append(subs_info)
        full_subs_str = ' | '.join(full_subs)
        self.master_counter_w_bad[full_subs_str]+=1    
    
    def set_master_no_bad(self, seq_instance):
        if 'bad' in seq_instance.bad_tag:
            return
        full_subs = []
        for i in range(len(seq_instance.names)):
            if seq_instance.subitutions[i]== []:
                sub = 'None'
            else:
                sub = ','.join(seq_instance.subitutions[i])
            subs_info = f'{seq_instance.names[i]}_sub={sub}'
            full_subs.append(subs_info)
        full_subs_str = ' | '.join(full_subs)
        self.master_counter_no_bad[full_subs_str] += 1
    
    
    def set_pair_wise_w_bad(self, seq_instance):
        
        for i in range(len(seq_instance.names)):
            if i == 0:
                
                name_of_comp = seq_instance.names[i]
                if seq_instance.subitutions[i]== []:
                    comp_sub = 'None'
                else:
                    comp_sub = ','.join(seq_instance.subitutions[i])
            else:
                if seq_instance.subitutions[i] == []:
                    comped_sub = 'None'
                else:
                    comped_sub = ','.join(seq_instance.subitutions[i])
                mut_comp = f'{name_of_comp}={comp_sub} | {seq_instance.names[i]}={comped_sub}'
                self.pair_wise_counters_w_bad[i][mut_comp] += 1