from Bio import SeqIO
import sys

def fasDict(i_f):
    seq_dict = {}
    for record in SeqIO.parse(i_f, "fasta"):
        seq_dict[record.id] = str(record.seq)
    return seq_dict

def printSeq(seq):
    count = 0
    while count < len(seq):
        print(seq[count: count + 70])
        count += 70

aa_seqs = fasDict(sys.argv[1])
nucl_seqs = fasDict(sys.argv[2])

for head, n_seq in nucl_seqs.items():
    if head in aa_seqs:
        aligned = aa_seqs[head]
        raw_aa = aligned.replace('-', '')
        count = 0
        nucl_aligned = ''
        for letter in aligned:
            if letter == '-':
                nucl_aligned += '---'
            elif letter == '?':
                nucl_aligned += '---'
                count += 1
            elif count < len(raw_aa) and letter == raw_aa[count]:
                nucl = count * 3
                nucl_aligned += n_seq[nucl:nucl + 3]
                count += 1
        print(f'>{head}')
        printSeq(nucl_aligned)

