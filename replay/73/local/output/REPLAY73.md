# 73 · Reusable computation and proof notes

Start at output/serre73_unconditional_review/README.md and the adjacent SEPARATION.md, SPLITTING.md, height.md, markings.md and descent/README.md. The three waves contain the original scripts, and milestones in their separate READMEs record earlier states. The two cloud_recovered.txt files contain the mathematical sections of the previous cloud reports, not the earlier cloud-only archives. Internal references to the latter have not been restored. Use the actual shared paths and do not assume that earlier clouds share a filesystem.

The source-only distribution contains original local Python, GP, C# and PowerShell sources and notes, with absolute links redirected to the corresponding 61/71 template files. The full distribution includes calculations, 36 cusp caches and the cross-level comparison inputs for 79, 83, 107. SHA256SUMS.txt at the root replaces historical manifests that would refer to unedited notes. The top-level audit requires Python 3.12 and python-flint 0.9.0, run from this root with assertions enabled.

    python -B -X utf8 output/serre73_unconditional_review/verify.py

This is a seven-part consistency check, not a full regeneration or proof of all geometric claims. See each wave for separate PARI/GP, NumPy, C# and PowerShell generation steps. To recompute the missing 36 caches from the public repository in a scratch copy, run output/serre73_wave3/third_audit/plans.py. The public tree e713c3ff48163c4f59357b260868720b4204297b at level73/ contains all three wave sources and all files other than the binary cusp caches and the later review. Preserve the relative output/ layout when combining.
