import numpy as np

def local_affine_alignment(seq1, seq2, match, mismatch, gap_open, gap_extend):
    """
    Implements the Smith-Waterman algorithm with Gotoh's improvement 
    for Affine Gap Penalties.
    """
    n, m = len(seq1), len(seq2)
    
    # M: Match/Mismatch matrix
    # X: Gap in sequence 1 matrix
    # Y: Gap in sequence 2 matrix
    M = np.zeros((n + 1, m + 1))
    X = np.zeros((n + 1, m + 1))
    Y = np.zeros((n + 1, m + 1))
    
    max_score = -1
    max_pos = (0, 0)

    # Fill the scoring matrices
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            # Calculate the substitution score
            score = match if seq1[i-1] == seq2[j-1] else mismatch
            
            # Local alignment recurrence: scores cannot be less than 0
            M[i, j] = max(0, score + max(M[i-1, j-1], X[i-1, j-1], Y[i-1, j-1]))
            X[i, j] = max(0, gap_open + M[i-1, j], gap_extend + X[i-1, j])
            Y[i, j] = max(0, gap_open + M[i, j-1], gap_extend + Y[i, j-1])
            
            # Identify the cell with the highest score to start traceback
            current_max = max(M[i, j], X[i, j], Y[i, j])
            if current_max > max_score:
                max_score = current_max
                max_pos = (i, j)

    return M, X, Y, max_pos, max_score

def traceback(seq1, seq2, M, X, Y, start_pos, gap_open):
    """
    Backtracks from the highest score to the first zero-score cell 
    to reconstruct the optimal local alignment strings.
    """
    align1, align2 = "", ""
    i, j = start_pos
    
    # Determine which matrix contains the starting maximum score
    current_mat = np.argmax([M[i, j], X[i, j], Y[i, j]])
    
    # Local alignment traceback stops when a score of 0 is reached
    while (i > 0 or j > 0) and max(M[i, j], X[i, j], Y[i, j]) > 0:
        if current_mat == 0: # From Match Matrix
            align1 = seq1[i-1] + align1
            align2 = seq2[j-1] + align2
            i -= 1; j -= 1
            current_mat = np.argmax([M[i, j], X[i, j], Y[i, j]])
        elif current_mat == 1: # From X Matrix (Insertion/Deletion)
            align1 = seq1[i-1] + align1
            align2 = "-" + align2
            i -= 1
            # Check if we should switch back to the Match matrix
            if X[i+1, j] == M[i, j] + gap_open: 
                current_mat = 0
        else: # From Y Matrix (Insertion/Deletion)
            align1 = "-" + align1
            align2 = seq2[j-1] + align2
            j -= 1
            if Y[i, j+1] == M[i, j] + gap_open: 
                current_mat = 0
            
    return align1, align2