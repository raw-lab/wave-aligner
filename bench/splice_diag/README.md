# Splice-mode diagnostics

Scripts used while developing `--splice` (not part of the benchmark tables):
`why.py` / `why2.py` / `why3.py` categorise short-read spliced reads whose primary
does not carry exactly the true introns (wrong locus, missing junction by overhang
length, re-examined or not, shifted, extra); `why_long.py` does the same per intron
for long reads; `rss_trace.py` samples a run's resident memory over time.
