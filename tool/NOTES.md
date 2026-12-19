# CairnWeave 0.3.0

## Algorithm

CairnWeave is a deterministic, unsupervised CPU binner. It uses sequence composition, the magnitude and direction of the abundance vector, contig end matches and optional evidence from read alignments. It estimates groups afresh for each assembly. It uses no identifier semantics, source labels, external models or persistent state.

### Composition and abundance

Count strand-canonical 5-mers from complete DNA windows and tabulate their canonical four-base prefixes. Ambiguous bases interrupt these windows. Subtract a GC-matched independent-base model in square-root frequency space, giving a residual profile for each word length. Compare squared Euclidean distances between residuals with partial discounting of differences in residual norm. Score the combined distance relative to a floor plus a sampling term proportional to the sum of reciprocal lengths. Evaluate GC fraction separately.

For coverage, separate the square-root vector of library means into its length and unit direction. Give short sequences and longer reads more sampling uncertainty. A repeat can agree on the direction while having an elevated total depth. Use logarithmic penalties for disagreement, allowing more variation for short fragments with physical links. Update group profiles by length, with lower leverage on coverage for fragments far from the receiving group's depth. A high variance-to-mean ratio increases the tolerance for deviations in total depth. When at least three libraries agree on the abundance direction, allow for near-integer copy ratios on short fragments. These scores are heuristics.

For the depth noise scale, sample the leading primary alignments in each readable BAM, using the largest of their sample medians with a multiplier for paired or unpaired reads. The default without BAM input is 215 bases. Widen the noise model if few ends have matches and the depth variance is low on short contigs, or long contigs dominate with little evidence of short-read noise.

### Link evidence

Sample invariant 29-mer hashes in sliding windows at both ends. Extend exact matches and distinguish facing overlaps from parallel shared tips. Discount high-degree ends and suppress matches between parallel paths that share both ends. When indexed alignments are available, inspect the best-covered indexed sample for each contig. Use BAI linear offsets near the ends. Skip some redundant short-read lookups on ends with strong, low-degree sequence links. Count paired observations at distinct coordinate pairs, taking the strongest interval per destination. Aggregate quality-weighted mate links, or look for SA tags for split reads. Combining two directions gives more weight to the stronger one to limit double counting.

### Merging

Begin with one cluster per contig. In each round propose a larger partner using physical links and a scan of sufficiently long candidates filtered by GC and total depth. Rank proposals by support, check the fit again on accumulated profiles and apply merges serially. More permissive rounds allow smaller groups to attach to larger ones. The final pass can accept atypical composition if coverage agrees closely, the receiver is much larger and alternative matches are poor. Each of three passes uses up to 12 rounds and looks at up to 8,192 of the longest representatives for unlinked placements. Physical links can propose additional candidates. Keep unresolved groups separate, including individual contigs.

Before accepting a proposed merge of two large groups, check for dispersed sequence redundancy. Hash canonical 21-mers from contig interiors, subsample at about one in 128 and retain at most 3,072 low hash values per group with coarse positions. Shared hashes across many distinct 8 kb regions can disqualify a merge. The aim is to keep homologous chromosomes with similar profiles separate. Length ties and equal proposal scores use FASTA order. At equal candidate scores the first candidate wins. Links are scanned in length rank order followed by unlinked candidates in depth and rank order. Feature and alignment processing run in parallel with ordered aggregation.

## Workflow

Build once with `binner/build.sh` using a C++17 compiler, OpenMP and the environment's zlib runtime for gzip decompression. The executable goes into the build copy. `binner/run.sh contigs.fna depth.tsv bams_manifest out.tsv threads` builds if needed and runs `main.cpp`. The stages are as follows.

1. `common.hpp` reads FASTA and joins mean and variance columns by contig identifier.
2. `ends.hpp` finds end matches. `alignments.hpp` interprets the manifest, resolving paths relative to it. A single dash disables alignment input. The code reads BAM headers and uses adjacent BAI files for optional link extraction.
3. `spectra.hpp` computes and updates composition and abundance profiles. `homology.hpp` samples interior sequence for the redundancy check. `cluster.hpp` scores and merges clusters.
4. `main.cpp` writes each contig identifier and its group ID separated by one tab, in FASTA order. `tool.json` declares the CPU DNA profile.

## References

No research references were used. I used the local task description and score.py to determine the interface and evaluation, and the supplied mini data for development. zlib provides only compressed byte I/O.

## Development results

### Inputs and baseline

The supplied mini set has 187 contigs, four libraries and six source labels. I inspected FASTA, depth, truth, BAM header and shared ends. The first eight FASTA records with their matching rows and a dash manifest were the smoke subset. I also kept all contigs and used just one library at a time, setting total depth to the retained mean and keeping that library's manifest entry. These are subsets of the same assembly. I used the labels for development diagnostics and selecting thresholds. All reported scores are in-sample.

I used the following commands from work, with outputs and test helpers outside binner. subset.py makes the subsets above. test.sh uses the commands shown below for mini and substitutes the subset directory and output name for other runs. check.py calls score.score_run with the data directory as both dataset and truth directory.

```sh
cp -r binner trial && trial/build.sh
python3 subset.py
bash test.sh smoke
bash test.sh mini
for d in s1 s2 s3 s4; do bash test.sh "$d"; done
ulimit -v 8388608
d=../dev/mini
/usr/bin/time -f "%e seconds, %M KiB" timeout 120 trial/run.sh "$d/contigs.fna" "$d/depth.tsv" "$d/bams" mini.tsv 8
python3 -B check.py "$d" mini.tsv show
```

The initial GC and depth baseline passed scoring with eight smoke assignments. On mini it assigned all 187 contigs to 34 bins with 98.262411 score points, no foreign eligible bases and 1.737589 split loss points. Wall time was 0.01 s with 14,120 KiB maximum RSS. The single-column subsets scored 65.890738, 89.234053, 63.812137 and 92.816322 points respectively at 0.01 s each. These times include process startup and exclude build and scoring. The timer rounds to hundredths of a second. The baseline sometimes merged two sources with similar GC fraction and depth.

I edited and built the next versions in trial and ran `trial/build.sh && bash test.sh smoke && bash suite.sh`. The suite loops over mini, s1, s2, s3 and s4 and calls the same test.sh. Interim runs were as follows.

| Variant | Mini points | Mini wall seconds | Single-library points range |
| --- | ---: | ---: | ---: |
| Residual word profiles and end links | 98.487378 | 0.01 | 98.226778 to 98.339712 |
| Add indexed alignment links | 98.588018 | 0.03 | 98.533885 to 98.554695 |
| Suppress parallel double matches and relax isolated well-supported placements | 100.000000 | 0.03 | 99.914178 to 99.934988 |

The third variant placed all 187 contigs in six bins, with no foreign eligible bases. Single-library scores were 99.914178, 99.934988, 99.914178 and 99.934988. A few small contigs remained in separate bins. These are development measurements on data used in tuning.

### Additional checks and optimizations

I inspected shared windows, depth dispersion, word distances and mate positions using temporary helpers in work. The following development commands use only mini and its subsets. The C++ analyses are separate from the tool. I used the known labels to compare features, including the effect of subtracting a GC-based expectation from word frequencies. For example, on the 116 contigs of at least 10 kb, comparing GC-adjusted 4-mer residuals by cosine distance with leave-one-contig-out source profiles gave zero nearest-source errors. This comparison uses labelled groups and does not measure unsupervised recovery.

```sh
python3 -B assm.py
python3 -B links.py
python3 -B depths.py
python3 -B profile.py
g++ -O3 -std=c++17 -fopenmp study.cpp -o study
(ulimit -v 8388608; timeout 120 ./study > study.tsv)
python3 -B metrics.py
(ulimit -v 8388608; timeout 120 python3 -B pairtest.py)
(ulimit -v 8388608; timeout 60 python3 -B pairinspect.py)
g++ -O3 -fopenmp hom.cpp -o hom && (ulimit -v 8388608; timeout 60 ./hom)
g++ -O3 -fopenmp inside.cpp -o inside && (ulimit -v 8388608; timeout 60 ./inside)
bash debug.sh
bash phase.sh
python3 -B samples.py
bash bench.sh
(ulimit -v 8388608; timeout 120 python3 -B timing.py trial)
python3 -B extras.py
for d in unindexed first2 first3; do bash test.sh "$d" | head -1; done
```

debug.sh compiled an instrumented iteration with `-DTRACE` to diagnose splits and merges. phase.sh timed stages using a temporary instrumented entry point. On the initial indexed implementation the alignment stage took about 18 ms with eight threads. samples.py selected original contigs by length with corresponding depth and truth rows, both for the full table and the individual library subsets. bench.sh ran `trial/build.sh` and `(ulimit -v 8388608; timeout 120 python3 -B sweep.py)` to check each input with indexed BAMs and with the dash manifest from smoke. extras.py retained either the first two or the first three samples or only sample 1 with an unindexed copy of the BAM.

The original 90 kb final anchor threshold split small groups. On the 128 contigs of at most 50 kb, reducing this threshold to 10 kb on small assemblies raised four-library quality with BAMs from 86.76 to 97.15. On the 97 contigs of at most 20 kb in sample 2, one resulting placement added 2,317 foreign bases. A stricter threshold for short unlinked single-library assignments removed this error. I also adjusted agreement tests for repeat depth, strong compositional signatures and mate support.

The timing helper runs the executable via run.sh nine times, measures elapsed time with Python's perf_counter_ns, and checks outputs for exact agreement within each set. On full mini the median for eight threads fell from 36.614 ms to 21.182 ms after using a mapped FASTA and skipping BAM work at well-linked ends. One single-library subset of contigs up to 50 kb lost accuracy when too many alignments were skipped (90.75 to 88.42 points). Retaining more lookups for short contigs recovered that loss. A run with the interior check and more short-contig BAM lookups took 25.545 ms median without changing the score on mini. I did not isolate the cost of the interior check in a separate timing experiment. Subsequent versions also parallelized end matching and added a depth index.

### Final fresh build and measurements

I ran `bash safety.sh` to compile the final code in trial using the following command.

```sh
g++ -std=c++17 -O1 -g -D_GLIBCXX_ASSERTIONS -fsanitize=undefined,float-divide-by-zero -fno-sanitize-recover=all -fopenmp -Wall -Wextra trial/main.cpp -l:libz.so.1 -o checked
for dir in smoke ../dev/mini unindexed s1 first2 first3; do
    timeout 120 ./checked "$dir/contigs.fna" "$dir/depth.tsv" "$dir/bams" checked.tsv 8
    python3 -B check.py "$dir" checked.tsv
done
```

All six invocations completed without a sanitizer diagnostic and passed the scorer. The 8 GiB virtual address-space limit was also in effect for this check. No build or inference failures occurred on the supplied data.

The fresh run assigned all **187 contigs** and **9,709,845 eligible bases** to **six bins** with **100.000000 GradeBins points**, six HQ bins and zero foreign eligible bases. The build took 4.21 s and used 298,792 KiB peak RSS. A separately timed eight-thread inference took 0.02 s with 15,420 KiB peak RSS. These RSS measurements are from /usr/bin/time. I measured inference time again over 15 calls per thread count, including starting run.sh, reading inputs and closing the output. These calls excluded build and scoring. The files were already in use and I did not try to evict them from the OS cache.

| CPU threads | Minimum ms | Median ms | Maximum ms |
| ---: | ---: | ---: | ---: |
| 1 | 103.663 | 104.213 | 105.458 |
| 4 | 33.947 | 34.272 | 35.042 |
| 8 | 23.148 | 23.357 | 25.064 |

Every one of the 45 outputs was byte-identical to the initially scored output. I ran `bash final_checks.sh && bash final_subsets.sh && (ulimit -v 8388608; timeout 120 python3 -B sweep.py fresh/run.sh)`. The following commands reproduce the main measurement in a clean work directory with no test helpers. The two smoke commands from final_checks.sh are included with the other subset checks below.

```sh
set -eu
ulimit -v 8388608
cp -R binner fresh
/usr/bin/time -f '%e s  %M KiB' timeout 120 fresh/build.sh
d=../dev/mini
/usr/bin/time -f '%e s  %M KiB' timeout 120 fresh/run.sh "$d/contigs.fna" "$d/depth.tsv" "$d/bams" bins.tsv 8
timeout 120 python3 -B - <<'PY'
import statistics, subprocess, sys, time
from pathlib import Path
sys.path.insert(0, '..')
import score
d, out = Path('../dev/mini'), Path('bins.tsv')
res = score.score_run(d, out, d, None)
for key in ('score_points','n_bins','assignments','n_hq','foreign_bp','assembly_bp'):
    print(key, res[key])
ref = out.read_bytes()
for t in (8, 1, 4):
    elapsed = []
    for _ in range(15):
        start = time.perf_counter_ns()
        subprocess.run(['fresh/run.sh',d/'contigs.fna',d/'depth.tsv',d/'bams',out,str(t)],check=True)
        elapsed.append((time.perf_counter_ns()-start)/1e6)
        assert out.read_bytes()==ref
    print(t,min(elapsed),statistics.median(elapsed),max(elapsed))
PY
```

### Final subset measurements

The table uses the same eight-thread inference command on selected inputs. Each indexed subset keeps its library's supplied BAM with its original reference dictionary. The code ignores alignments to excluded contigs. The unindexed check uses a copy of the supplied first BAM with no adjacent BAI. All rows had zero foreign eligible bases. Lower scores here came from splitting sources.

| Input on mini | Contigs | Bins | Points | Wall s |
| --- | ---: | ---: | ---: | ---: |
| Each single library separately, indexed | 187 | 8 | 99.934988 | 0.02 each |
| First two libraries | 187 | 7 | 99.968279 | 0.02 |
| First three libraries | 187 | 6 | 100.000000 | 0.02 |
| First library without index | 187 | 12 | 99.612000 | 0.01 |
| Four libraries, dash manifest | 187 | 8 | 99.953825 | 0.01 |
| Four libraries, longer than 50 kb | 59 | 6 | 100.000000 | 0.01 |
| Four libraries, at most 100 kb | 163 | 7 | 99.859413 | 0.01 |
| Four libraries, at most 50 kb | 128 | 9 | 97.245929 | 0.01 |
| Four libraries, at most 20 kb | 97 | 11 | 95.590507 | 0.01 |

The final sweep also combined the length selections with individual libraries and a dash manifest. The lowest result was 79.15 points on the contigs up to 20 kb with library 3 and no alignments. These small subsets omit many potential anchors. They do not measure performance on independent assemblies.

```sh
timeout 120 fresh/run.sh smoke/contigs.fna smoke/depth.tsv smoke/bams format.tsv 8
python3 -B check.py smoke format.tsv
set -eu
ulimit -v 8388608
for d in s1 s2 s3 s4 first2 first3 unindexed smoke long0 mid0 short0 tiny0; do
 /usr/bin/time -f "$d %e s  %M KiB" timeout 120 fresh/run.sh "$d/contigs.fna" "$d/depth.tsv" "$d/bams" subset.tsv 8
 python3 -B check.py "$d" subset.tsv
done
d=../dev/mini
/usr/bin/time -f 'dash %e s  %M KiB' timeout 120 fresh/run.sh "$d/contigs.fna" "$d/depth.tsv" smoke/bams dash.tsv 8
python3 -B check.py "$d" dash.tsv
```

## Limits

CairnWeave supports DNA on CPU. It expects regular FASTA and tabular depth files, a mean and variance pair per sample, and the BAM manifest in sample order. The build targets the supplied Linux C++17 environment with OpenMP and libz.so.1. Sequence lengths and BAM reference indices must fit in signed 32-bit integers.

Similar strains, uneven coverage, repetitive sequences and shared mobile elements can cause false joins or splits. Short contigs may lack enough information for a unique match. The merge procedure is greedy and cannot undo a bad early merge. The limit on the number of unlinked candidates can miss small groups in large assemblies. The model uses one effective read length across libraries.

Alignment links require coordinate-sorted BGZF BAM with a readable BAI. Only selected windows in one sample per contig are used for link extraction. A missing index disables links from that sample. The method can still use the depth table, sequence and any readable BAM header sample. A dash disables BAM access altogether. Split-read support depends on SA tags.

Only one short paired-read assembly was supplied. Accuracy on HiFi-like and mixed libraries, effectiveness of split-read support, protection against extensive strain redundancy, generalization to new communities, and large-assembly runtime and memory were not measured because suitable inputs were unavailable. I did not measure cold-cache throughput, offline panel scores or comparisons to reference binners. The development environment did not provide those controlled comparisons.
