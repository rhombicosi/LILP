scale = 100
hp_mismatch = {'GA': -0.9 * scale, 'GG': -0.8 * scale, 'UU' : -0.9 * scale}
spec_GU_clos = -2.2 * scale # ggg...u
AU_end_penalty = 0.45 * scale # a...u
GU_end_penalty = 0.45 * scale # g...u valid for wc helices only
c3_loop = 1.5 * scale # ***ccc***
all_C_loop_A = 0.3 * scale # ***c...c***
all_C_loop_B = 1.6 * scale # ***c...c***



# Special 3-nucleotide hairpin loop energies
special_hairpin_3nt_energy = {
    "CAACG": 6.8,
    "GUUAC": 6.9
}

# Special 4-nucleotide hairpin loop energies
special_hairpin_4nt_energy = {
    "CUACGG": 2.8,
    "CUCCGG": 2.7,
    "CUUCGG": 3.7,
    "CUUUGG": 3.7,
    "CCAAGG": 3.3,
    "CCCAGG": 3.4,
    "CCGAGG": 3.5,
    "CCUAGG": 3.7,
    "CCACGG": 3.7,
    "CCGCGG": 3.6,
    "CCUCGG": 2.5,
    "CUAAGG": 3.6,
    "CUCAGG": 3.7,
    "CUUAGG": 3.5,
    "CUGCGG": 2.8,
    "CAACGG": 5.5
}

# Special 6-nucleotide hairpin loop energies
special_hairpin_6nt_energy = {
    "ACAGUGCU": 2.9,
    "ACAGUGAU": 3.6,
    "ACAGUGUU": 1.8,
    "ACAGUACU": 2.8
}

# Scale all special hairpin energies by 100
for energies in (
    special_hairpin_3nt_energy,
    special_hairpin_4nt_energy,
    special_hairpin_6nt_energy
):
    for seq in energies:
        energies[seq] = int(energies[seq] * 100)

# Unified special hairpin energies
special_hairpin_energies = {
    3: special_hairpin_3nt_energy,
    4: special_hairpin_4nt_energy,
    6: special_hairpin_6nt_energy
}
