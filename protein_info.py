
class VirusLevel():
    def __init__(self, assesion_num, protein_level_mpro, protein_level_cleavagesite, dt=None, s_loc=None, g_loc=None):
        self.id = assesion_num
        self.datetime = dt
        self.specific_location = s_loc
        self.general_location = g_loc
        self.mpro_ref = protein_level_mpro
        self.cleavage_site = protein_level_cleavagesite
        self.virus_quiality = 'Not Checked' 

    def check_quality(self):
        mpro_protein_level = self.mpro_ref
        if mpro_protein_level.seq_quality == 'bad':
            self.virus_quiality = 'bad' 
        else:
            self.virus_quiality = 'good'

    
    def __add__(self, other): #this wont work need getattr() funtion
        list_of_clevage_sites = ['C4','C5','C6','C7','C8','C9','C10_11','C10_12','C12','C13','C14','C15'] 
        for site in list_of_clevage_sites:
            other_site = other.site
            if other_site != None:
                self.site = other.site

        
    
   
class ProteinLevel():
    def __init__(self, assesion_num, name, seq, seq_quality, subitutions, subitution_nucl_seq,
                 synonymous_count=None, synonymous_mutations=None):
        self.id = assesion_num
        self.protein_name = name
        self.seq = seq
        self.seq_quality = seq_quality
        self.subitutions = subitutions
        self.sub_nucl_seq = subitution_nucl_seq
        self.synonymous_count = synonymous_count
        self.synonymous_mutations = synonymous_mutations
