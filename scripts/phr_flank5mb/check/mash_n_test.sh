#!/bin/bash
# Does mash skip k-mers that contain N? Sketch a 50 kb random sequence A, A with its first 25 kb set to N (B), and the second
# half of A alone (C). If N k-mers are skipped, B and C give the same sketch (distance 0) and B vs A has Jaccard ~0.5.
set -euxo pipefail
export PATH=/gnu/store/zpvpvr4lmqlsb07lcapwjjh4ybp1cba6-mash-2.1/bin:$PATH
T=$(mktemp -d); cd $T
python3 -c "
import random; random.seed(1); a=''.join(random.choice('ACGT') for _ in range(50000))
open('A.fa','w').write('>A\n'+a+'\n'); open('B.fa','w').write('>B\n'+'N'*25000+a[25000:]+'\n'); open('C.fa','w').write('>C\n'+a[25000:]+'\n')"
for x in A B C; do mash sketch -k 21 -s 10000 -o $x $x.fa > /dev/null 2>&1; done
mash dist A.msh B.msh; mash dist B.msh C.msh; mash dist A.msh C.msh
cd /; rm -r $T
