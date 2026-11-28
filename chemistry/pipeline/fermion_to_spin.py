"""
Fermionic Hamiltonian to Spin-1/2 Hamiltonian Converter
========================================================

Reads a fermionic Hamiltonian in second-quantized form and converts it to
a spin-1/2 (qubit) Hamiltonian using the Jordan-Wigner transformation.

Input format:
    # coefficient [operator_string]
    coeff_1 [i^ j^ k l]    # two-body term: a†_i a†_j a_k a_l
    coeff_2 [p^ q]         # one-body term: a†_p a_q
    coeff_3 []             # constant/identity term

Output format:
    # coefficient site1 P1 site2 P2 ...
    1.5 0 X 1 X
    2.5 0 Y 1 Z 2 Z
    3.0                    # identity term (no Pauli operators)

Jordan-Wigner Transformation:
    a†_j = (Z_0 ⊗ Z_1 ⊗ ... ⊗ Z_{j-1}) ⊗ (X_j - iY_j)/2
    a_j  = (Z_0 ⊗ Z_1 ⊗ ... ⊗ Z_{j-1}) ⊗ (X_j + iY_j)/2
"""

import re
from collections import defaultdict
from typing import Dict, List, Tuple


def parse_fermion_hamiltonian(filename: str) -> List[Tuple[complex, List[Tuple[int, bool]]]]:
    """
    Parse a fermionic Hamiltonian from a file.
    
    Args:
        filename: Path to input file
        
    Returns:
        List of (coefficient, operators) where operators is list of (site, is_creation)
    """
    terms = []
    
    with open(filename, 'r') as f:
        text = f.read()
    
    # Pattern: coefficient [operator_string]
    # Handles: 1.0, -2.5, 1.0+0.5j, -0.5j, 1e-3, etc.
    pattern = r'([+-]?[\d.eE+-]*[jJ]|[+-]?\s*[\d.eE+-]+(?:[+-][\d.eE+-]*[jJ])?)\s*\[([^\]]*)\]'
    
    for line in text.strip().split('\n'):
        # Remove comments
        line = line.split('#')[0].strip()
        if not line:
            continue
        
        for match in re.finditer(pattern, line):
            coeff_str = match.group(1).strip().replace(' ', '')
            op_string = match.group(2).strip()
            
            # Parse coefficient (handle complex numbers)
            try:
                if 'j' in coeff_str.lower():
                    coeff = complex(coeff_str)
                else:
                    coeff = complex(float(coeff_str))
            except ValueError:
                print(f"Warning: Could not parse coefficient '{coeff_str}'")
                continue
            
            # Parse operators
            operators = []
            if op_string:
                for op in op_string.split():
                    if op.endswith('^'):
                        site = int(op[:-1])
                        operators.append((site, True))   # creation
                    else:
                        site = int(op)
                        operators.append((site, False))  # annihilation
            
            terms.append((coeff, operators))
    
    return terms


# Pauli multiplication table: (P1, P2) -> (coefficient, P_result)
PAULI_MULT = {
    ('I', 'I'): (1, 'I'), ('I', 'X'): (1, 'X'), ('I', 'Y'): (1, 'Y'), ('I', 'Z'): (1, 'Z'),
    ('X', 'I'): (1, 'X'), ('X', 'X'): (1, 'I'), ('X', 'Y'): (1j, 'Z'), ('X', 'Z'): (-1j, 'Y'),
    ('Y', 'I'): (1, 'Y'), ('Y', 'X'): (-1j, 'Z'), ('Y', 'Y'): (1, 'I'), ('Y', 'Z'): (1j, 'X'),
    ('Z', 'I'): (1, 'Z'), ('Z', 'X'): (1j, 'Y'), ('Z', 'Y'): (-1j, 'X'), ('Z', 'Z'): (1, 'I'),
}


def multiply_pauli_strings(ps1: Dict[int, str], c1: complex,
                           ps2: Dict[int, str], c2: complex) -> Tuple[Dict[int, str], complex]:
    """
    Multiply two Pauli strings: (c1 * ps1) * (c2 * ps2).
    
    Args:
        ps1, ps2: Dict mapping site -> Pauli ('X', 'Y', 'Z')
        c1, c2: Coefficients
        
    Returns:
        (result_pauli_string, result_coefficient)
    """
    all_sites = sorted(set(ps1.keys()) | set(ps2.keys()))
    
    coeff = c1 * c2
    result = {}
    
    for site in all_sites:
        p1 = ps1.get(site, 'I')
        p2 = ps2.get(site, 'I')
        phase, p_result = PAULI_MULT[(p1, p2)]
        coeff *= phase
        if p_result != 'I':
            result[site] = p_result
    
    return result, coeff


def creation_operator_jw(site: int) -> List[Tuple[Dict[int, str], complex]]:
    """
    Jordan-Wigner transform of a†_site.
    
    a†_j = (Z_0 ⊗ ... ⊗ Z_{j-1}) ⊗ (X_j - iY_j)/2
    
    Returns list of (pauli_string_dict, coefficient) terms.
    """
    z_string = {k: 'Z' for k in range(site)}
    
    # (X_j - iY_j)/2 = X_j/2 - i*Y_j/2
    term_x = {**z_string, site: 'X'}
    term_y = {**z_string, site: 'Y'}
    
    return [(term_x, 0.5), (term_y, -0.5j)]


def annihilation_operator_jw(site: int) -> List[Tuple[Dict[int, str], complex]]:
    """
    Jordan-Wigner transform of a_site.
    
    a_j = (Z_0 ⊗ ... ⊗ Z_{j-1}) ⊗ (X_j + iY_j)/2
    
    Returns list of (pauli_string_dict, coefficient) terms.
    """
    z_string = {k: 'Z' for k in range(site)}
    
    # (X_j + iY_j)/2 = X_j/2 + i*Y_j/2
    term_x = {**z_string, site: 'X'}
    term_y = {**z_string, site: 'Y'}
    
    return [(term_x, 0.5), (term_y, 0.5j)]


def jordan_wigner_transform(fermion_terms: List[Tuple[complex, List[Tuple[int, bool]]]],
                            tol: float = 1e-12) -> Dict[Tuple[Tuple[int, str], ...], complex]:
    """
    Apply Jordan-Wigner transformation to a fermionic Hamiltonian.
    
    Args:
        fermion_terms: List of (coefficient, operators) from parse_fermion_hamiltonian
        tol: Tolerance for dropping small terms
        
    Returns:
        Dict mapping frozen pauli_string -> coefficient
        pauli_string is tuple of (site, pauli) sorted by site
    """
    result = defaultdict(complex)
    
    for coeff, operators in fermion_terms:
        if not operators:
            # Identity term
            result[()] += coeff
            continue
        
        # Start with coefficient * identity
        current_terms = [({}, coeff)]
        
        # Multiply in each fermionic operator
        for site, is_creation in operators:
            if is_creation:
                jw_terms = creation_operator_jw(site)
            else:
                jw_terms = annihilation_operator_jw(site)
            
            # Multiply current_terms by jw_terms
            new_terms = []
            for ps1, c1 in current_terms:
                for ps2, c2 in jw_terms:
                    ps_new, c_new = multiply_pauli_strings(ps1, c1, ps2, c2)
                    if abs(c_new) > tol:
                        new_terms.append((ps_new, c_new))
            
            current_terms = new_terms
        
        # Accumulate into result
        for ps, c in current_terms:
            # Convert dict to sorted tuple for hashing
            key = tuple(sorted(ps.items()))
            result[key] += c
    
    # Remove near-zero terms
    return {k: v for k, v in result.items() if abs(v) > tol}


def format_spin_hamiltonian(spin_ham: Dict[Tuple[Tuple[int, str], ...], complex],
                            tol: float = 1e-12) -> str:
    """
    Format spin Hamiltonian as string in the requested format.
    
    Output format:
        coeff site1 P1 site2 P2 ...
        
    Example:
        1.5 0 X 1 X
        2.5 0 Y 1 Z 2 Z
        3.0
    """
    lines = []
    
    for pauli_string, coeff in sorted(spin_ham.items(), key=lambda x: (len(x[0]), x[0])):
        if abs(coeff) < tol:
            continue
        
        # Format coefficient
        if abs(coeff.imag) < tol:
            coeff_str = f"{coeff.real:.10g}"
        elif abs(coeff.real) < tol:
            coeff_str = f"{coeff.imag:.10g}j"
        else:
            coeff_str = f"({coeff.real:.10g}{coeff.imag:+.10g}j)"
        
        # Format Pauli string
        if pauli_string:
            pauli_str = " ".join(f"{site} {pauli}" for site, pauli in pauli_string)
            lines.append(f"{coeff_str} {pauli_str}")
        else:
            # Identity term
            lines.append(f"{coeff_str}")
    
    return "\n".join(lines)


def convert_fermion_to_spin(input_file: str, output_file: str, tol: float = 1e-12):
    """
    Main function: read fermionic Hamiltonian, apply JW transform, write spin Hamiltonian.
    
    Args:
        input_file: Path to input fermionic Hamiltonian file
        output_file: Path to output spin Hamiltonian file
        tol: Tolerance for dropping small terms
    """
    # Parse input
    print(f"Reading fermionic Hamiltonian from {input_file}...")
    fermion_terms = parse_fermion_hamiltonian(input_file)
    print(f"  Found {len(fermion_terms)} fermionic terms")
    
    # Transform
    print("Applying Jordan-Wigner transformation...")
    spin_ham = jordan_wigner_transform(fermion_terms, tol=tol)
    print(f"  Generated {len(spin_ham)} spin terms")
    
    # Write output
    print(f"Writing spin Hamiltonian to {output_file}...")
    output_text = format_spin_hamiltonian(spin_ham, tol=tol)
    
    with open(output_file, 'w') as f:
        f.write("# Spin-1/2 Hamiltonian (Jordan-Wigner transformed)\n")
        f.write("# Format: coefficient site1 Pauli1 site2 Pauli2 ...\n")
        f.write(output_text)
        f.write("\n")
    
    print("Done!")
    return spin_ham


# ============================================================================
# Example / Test
# ============================================================================

if __name__ == "__main__":
    import sys
    
    # Create example input file
    example_input = """# Example fermionic Hamiltonian
# One-body terms (hopping)
-1.0 [0^ 1]
-1.0 [1^ 0]
-1.0 [1^ 2]
-1.0 [2^ 1]

# Number operators  
0.5 [0^ 0]
0.5 [1^ 1]
0.5 [2^ 2]

# Two-body interaction
0.25 [0^ 1^ 1 0]

# Constant
-0.75 []
"""
    
    example_file = "/home/claude/example_fermion.txt"
    output_file = "/home/claude/example_spin.txt"
    
    # Write example input
    with open(example_file, 'w') as f:
        f.write(example_input)
    print(f"Created example input file: {example_file}")
    print("=" * 60)
    print("Input (fermionic):")
    print(example_input)
    print("=" * 60)
    
    # Convert
    spin_ham = convert_fermion_to_spin(example_file, output_file)
    
    print("=" * 60)
    print("Output (spin-1/2):")
    with open(output_file, 'r') as f:
        print(f.read())
    print("=" * 60)
    
    # Command line usage
    if len(sys.argv) == 3:
        convert_fermion_to_spin(sys.argv[1], sys.argv[2])
    elif len(sys.argv) > 1 and sys.argv[1] not in ['-h', '--help']:
        print(f"\nUsage: python {sys.argv[0]} input_file output_file")
