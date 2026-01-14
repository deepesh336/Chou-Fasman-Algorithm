p_helix = {
    'E': 1.53, 'A': 1.45, 'L': 1.34, 'H': 1.24, 'M': 1.20,
    'Q': 1.17, 'W': 1.14, 'V': 1.14, 'F': 1.12, 'K': 1.07,
    'I': 1.00, 'D': 0.98, 'T': 0.82, 'S': 0.79, 'R': 0.79,
    'C': 0.77, 'N': 0.73, 'Y': 0.61, 'P': 0.59, 'G': 0.53
}

p_strand = {
    'M': 1.67, 'V': 1.65, 'I': 1.60, 'C': 1.30, 'Y': 1.29,
    'F': 1.28, 'Q': 1.23, 'L': 1.22, 'T': 1.20, 'W': 1.19,
    'A': 0.97, 'R': 0.90, 'G': 0.81, 'D': 0.80, 'K': 0.74,
    'S': 0.72, 'H': 0.71, 'N': 0.65, 'P': 0.62, 'E': 0.26
}

sequence = "MAQWNQLQQLDTRYLEQLHQLYSDSFPMELRQFLAPWIESQDWAYAASKESHATLVFHNLLGEIDQQYSRFLQESNVLYQHNLRRIKQFLQSRYLEKPMEIARIVARCLWEESRLLQTAATAAQQGGQANHPTAAVVTEKQQMLEQHLQDVRKRVQDLEQKMKVVENLQDDFDFNYKTLKSQGDMQDLNGNNQSVTRQKMQQLEQMLTALDQMRRSIVSELAGLLSAMEYVQKTLTDEELADWKRRQQIACIGGPPNICLDRLENWITSLAESQLQTRQQIKKLEELQQKVSYKGDPIVQHRPMLEERIVELFRNLMKSAFVVERQPCMPMHPDRPLVIKTGVQFTTKVRLLVKFPELNYQLKIKVCIDKDSGDVAALRGSRKFNILGTNTKVMNMEESNNGSLSAEFKHLTLREQRCGNGGRANCDASLIVTEELHLITFETEVYHQGLKIDLETHSLPVVVISNICQMPNAWASILWYNMLTNNPKNVNFFTKPPIGTWDQVAEVLSWQFSSTTKRGLSIEQLTTLAEKLLGPGVNYSGCQITWAKFCKENMAGKGFSFWVWLDNIIDLVKKYILALWNEGYIMGFISKERERAILSTKPPGTFLLRFSESSKEGGVTFTWVEKDISGKTQIQSVEPYTKQQLNNMSFAEIIMGYKIMDATNILVSPLVYLYPDIPKEEAFGKYCRPESQEHPEADPGSAAPYLKTKFICVTPTTCSNTIDLPMSPRTLDSLMQFGNNGEGAEPSAGGQFESLTFDMELTSECATSPM"

def find_regions(seq, prop, for_helix):
    length = len(seq)
    regions = []
    win_size = 6 if for_helix else 5
    min_high = 4 if for_helix else 3
    cutoff = 1.0

    i = 0
    while i <= length - win_size:
        win_props = []
        for j in range(i, i + win_size):
            win_props.append(prop[seq[j]])
        high_num = 0
        for p in win_props:
            if p >= cutoff:
                high_num += 1
        if high_num >= min_high:
            start = i
            end = i + win_size - 1

            while end + 1 < length:
                tet_start = end - 2
                if tet_start < 0:
                    break
                tet_props = []
                for k in range(tet_start, tet_start + 4):
                    tet_props.append(prop[seq[k]])
                tet_avg = sum(tet_props) / 4
                if tet_avg >= cutoff:
                    end += 1
                else:
                    break

            while start - 1 >= 0:
                tet_start = start - 3
                if tet_start < 0:
                    break
                tet_props = []
                for k in range(tet_start, tet_start + 4):
                    tet_props.append(prop[seq[k]])
                tet_avg = sum(tet_props) / 4
                if tet_avg >= cutoff:
                    start -= 1
                else:
                    break

            if end - start + 1 >= win_size:
                regions.append((start, end))

        i += 1

    if len(regions) == 0:
        return []
    regions.sort()
    merged = [regions[0]]
    for curr in regions[1:]:
        prev = merged[-1]
        if curr[0] <= prev[1] + 1:
            merged[-1] = (prev[0], max(prev[1], curr[1]))
        else:
            merged.append(curr)
    return merged

helix_regions = find_regions(sequence, p_helix, True)

strand_regions = find_regions(sequence, p_strand, False)

n = len(sequence)
helix_mark = [False] * n
for s, e in helix_regions:
    for pos in range(s, e + 1):
        helix_mark[pos] = True

strand_mark = [False] * n
for s, e in strand_regions:
    for pos in range(s, e + 1):
        strand_mark[pos] = True

conflicts = []
conf_start = -1
for pos in range(n):
    if helix_mark[pos] and strand_mark[pos]:
        if conf_start == -1:
            conf_start = pos
    else:
        if conf_start != -1:
            conflicts.append((conf_start, pos - 1))
            conf_start = -1
if conf_start != -1:
    conflicts.append((conf_start, n - 1))

structure = ['_'] * n
for pos in range(n):
    if helix_mark[pos] and not strand_mark[pos]:
        structure[pos] = 'H'
    elif strand_mark[pos] and not helix_mark[pos]:
        structure[pos] = 'S'

for c_s, c_e in conflicts:
    c_len = c_e - c_s + 1
    h_sum = 0
    for pos in range(c_s, c_e + 1):
        h_sum += p_helix[sequence[pos]]
    h_avg = h_sum / c_len

    s_sum = 0
    for pos in range(c_s, c_e + 1):
        s_sum += p_strand[sequence[pos]]
    s_avg = s_sum / c_len

    choice = 'H' if h_avg > s_avg else 'S'
    for pos in range(c_s, c_e + 1):
        structure[pos] = choice

print("a) Helical regions:")
for s, e in helix_regions:
    print(f"Residues {s+1}-{e+1}: {sequence[s:e+1]}")

print("\nb) Beta strand regions:")
for s, e in strand_regions:
    print(f"Residues {s+1}-{e+1}: {sequence[s:e+1]}")

print("\nc) Conflicting regions:")
for s, e in conflicts:
    print(f"Residues {s+1}-{e+1}: {sequence[s:e+1]}")

print("\nFinal assignment for the complete sequence:")
print("".join(structure))