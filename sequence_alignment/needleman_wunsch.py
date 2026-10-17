def needleman_wunsch(seq1, seq2, match=1, mismatch=-1, gap=-1):
    """
    Implements the Needleman-Wunsch algorithm for global sequence alignment.
    
    Args:
        seq1 (str): First sequence.
        seq2 (str): Second sequence.
        match (int): Score for matching characters.
        mismatch (int): Penalty for mismatching characters.
        gap (int): Penalty for gaps.
        
    Returns:
        tuple: (aligned_seq1, aligned_seq2, score)
    """
    # 1. Initialization
    # Create a matrix of size (len(seq1) + 1) x (len(seq2) + 1)
    rows = len(seq1) + 1
    cols = len(seq2) + 1
    score_matrix = [[0 for _ in range(cols)] for _ in range(rows)]

    # Fill the first row and column with gap penalties
    for i in range(1, rows):
        score_matrix[i][0] = i * gap
    for j in range(1, cols):
        score_matrix[0][j] = j * gap

    # 2. Fill the matrix
    for i in range(1, rows):
        for j in range(1, cols):
            # Check if letters match
            if seq1[i-1] == seq2[j-1]:
                score = score_matrix[i-1][j-1] + match
            else:
                score = score_matrix[i-1][j-1] + mismatch
            
            # The value in the cell is the maximum of (Match/Mismatch, Gap in seq1, Gap in seq2)
    
            # We take the maximum of the three possible directions
            score_matrix[i][j] = max(score, 
                                      score_matrix[i-1][j] + gap, 
                                      score_matrix[i][j-1] + gap)

    # 3. Traceback
    # This part reconstructs the actual strings from the scores by working backwards
    aligned_seq1 = ""
    aligned_seq2 = ""
    i, j = rows - 1, cols - 1

    while i > 0 and j > 0:
        current_score = score_matrix[i][j]
        diagonal_score = score_matrix[i-1][j-1]
        up_score = score_matrix[i-1][j]
        left_score = score_matrix[i][j-1]

        # Determine which move led to the current score
        if current_score == diagonal_score + (match if seq1[i-1] == seq2[j-1] else mismatch):
            aligned_seq1 = seq1[i-1] + aligned_seq1
            aligned_seq2 = seq2[j-1] + aligned_seq2
            i -= 1
            j -= 1
        elif current_score == up_score + gap:
            aligned_seq1 = seq1[i-1] + aligned_seq1
            aligned_seq2 = "-" + aligned_seq2
            i -= 1
        else:
            aligned_seq1 = "-" + aligned_seq1
            aligned_seq2 = seq2[j-1] + aligned_seq2
            j -= 1

    # Add remaining characters if one sequence is longer than the other
    while i > 0:
        aligned_seq1 = seq1[i-1] + aligned_seq1
        aligned_seq2 = "-" + aligned_seq2
        i -= 1
    while j > 0:
        aligned_seq1 = "-" + aligned_seq1
        aligned_seq2 = seq2[j-1] + aligned_seq2
        j -= 1

    return aligned_seq1, aligned_seq2, score_matrix[rows-1][cols-1]

# This part allows us to test it immediately
if __name__ == "__main__":
    # Example: A short test case
    s1 = "GATTACA"
    s2 = "GCATGC"
    
    res1, res2, score = needleman_wunsch(s1, s2)
    
    print(f"Sequence 1: {res1}")
    print(f"Sequence 2: {res2}")
    print(f"Final Alignment Score: {score}")
