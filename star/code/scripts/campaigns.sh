#!/usr/bin/env bash
# The campaigns of this study, as lists of campaign.sh runs. Each line is one machine with 16 CPUs (NCPU=16) running
# for DUR seconds; we ran all lines of a campaign at the same time on separate cluster nodes. Run the lines on your own
# machines, or in sequence:  code/scripts/campaigns.sh main1 | bash   (prints the commands; 27 x 2 h for main1).
#   main1     the main campaign: all engines, all surfaces, 87 alignment parameters + 13 solo parameters          27 machines x 2 h
#   main2     the default-parameter campaign: default parameters only (SRF_NOPARAMS=1), worlds without the small-bin index    5 machines x 1 h
#   concolic1 SymQEMU + AFL++ hybrid on the raw-file surfaces (concolic/campaign.sh)          3 machines x 50 min
C=code/scripts/campaign.sh
case ${1:?main1|main2|concolic1} in
main1)
  for spec in afl:align:2 afl-blind:align:2 libafl:align:2 libfuzzer:align:2 hfuzz:align:2 \
              afl:solo:1 afl-blind:solo:1 libafl:solo:1 libfuzzer:solo:1 hfuzz:solo:1 \
              afl:fastq:1 afl-blind:fastq:1 libfuzzer:fastq:1 hfuzz:fastq:1 \
              afl:fasta:1 afl-blind:fasta:1 libfuzzer:fasta:1 hfuzz:fasta:1 \
              afl:gtf:1 afl-blind:gtf:1 libfuzzer:gtf:1 hfuzz:gtf:1; do
    IFS=: read e s n <<< "$spec"
    for i in $(seq 1 $n); do echo "ENGINE=$e SURFACE=$s TAG=main1 DUR=7200 NCPU=16 $C"; done
  done ;;
main2)
  # worlds_b: the same worlds with the many-contig world indexed at the default --genomeChrBinNbits
  # (build it with: WORLDS_OUT=\$SRF/worlds_b SMALL_BINS=0 STEPS=worlds code/scripts/build.sh)
  for spec in afl:align libafl:align libfuzzer:align hfuzz:align afl:solo; do
    IFS=: read e s <<< "$spec"
    echo "ENGINE=$e SURFACE=$s TAG=main2 DUR=3600 NCPU=16 WORLDS=\$SRF/worlds_b SRF_NOPARAMS=1 $C"
  done ;;
concolic1)
  for s in fastq fasta gtf; do echo "SURFACE=$s TAG=concolic1 DUR=3000 NCPU=16 code/concolic/campaign.sh"; done ;;
esac
