"""Papers that must be cited when using a stored geometry."""

CITATIONS = {
    "SSX_dimer_1996": (
        "S. S. Xantheas, J. Chem. Phys. 104, 8821 (1996).\n"
        '"On the importance of the fragment relaxation energy terms in the\n'
        "estimation of the basis set superposition error correction to the\n"
        'intermolecular interaction energy."'
    ),
    "TTMb_2002": (
        "S. S. Xantheas, C. J. Burnham and R. J. Harrison, J. Chem. Phys. 116, 1493 (2002).\n"
        '"Development of Transferable Interaction Potentials for Water:\n'
        'II. Accurate Energetics of the First Few Water Clusters from First Principles."'
    ),
    "SSX_7mer_20XX": "E. Apra and S. S. Xantheas, unpublished results.",
    "SSX_octamer_2004": (
        "S. S. Xantheas and E. Apra, J. Chem. Phys. 120, 823 (2004).\n"
        '"The binding energies of the D2d and S4 water octamer isomers:\n'
        'High-level electronic structure and empirical potential results."'
    ),
    "SSX_11mer_2006": (
        "S. Bulusu, S. Yoo, E. Apra, S. Xantheas and X. C. Zeng, J. Phys. Chem. A 110, 11781 (2006).\n"
        '"Lowest-Energy Structures of Water Clusters (H2O)11 and (H2O)13."'
    ),
    "SSX_dodecamer_2004": (
        "G. S. Fanourgakis, E. Apra and S. S. Xantheas, J. Chem. Phys. 121, 2655 (2004).\n"
        '"High-level ab-initio calculations for the four low-lying families of minima of (H2O)20:\n'
        'I. Estimates of MP2/CBS binding energies and comparison with empirical potentials."'
    ),
    "SSX_17mer_2005": (
        "A. Lagutschenkov, G. S. Fanourgakis, G. Niedner-Schatteburg and S. S. Xantheas,\n"
        "J. Chem. Phys. 122, 194310 (2005).\n"
        '"The spectroscopic signature of the \'all-surface\' to \'internally solvated\'\n'
        'structural transition in water clusters in the n = 17-21 size regime."'
    ),
}

JRH_POLAR_2009 = (
    "J. R. Hammond, N. Govind, K. Kowalski, J. Autschbach and S. S. Xantheas,\n"
    "J. Chem. Phys. 131, 214103 (2009).\n"
    '"Accurate dipole polarizabilities for water clusters N=2-12 at the coupled-cluster\n'
    'level of theory and benchmarking of various density functionals."'
)


def citation_for(key: str | None) -> str | None:
    if key is None:
        return None
    return "You are using a geometry from the following work, which must be cited:\n" + CITATIONS[key]
