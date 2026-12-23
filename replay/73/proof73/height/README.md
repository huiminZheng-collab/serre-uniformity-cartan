# Height and CM evidence

[HEIGHT.md](HEIGHT.md) derives the horizontal and vertical terms and identifies the extra inputs needed for the reduced height matrix. [CM.md](CM.md) proves the interval and finite field certificates for the CM curves and cyclic nonloop tests. The reference PDFs and plain text extracts correspond to the cited original papers. The computation read the supplied level-73 files at revision e713c3ff48163c4f59357b260868720b4204297b.

Run **bash run.sh** in this directory with the adjacent evidence/source checkout retained. The recorded second run used Python 3.12.14, NumPy 2.3.5 and g++ 14.2.0. It completed with all digests matching, see replay.log. The script rebuilds and replaces generated tables and logs in this directory. It does not download anything. File hashes are in evidence.sha256. Source comparisons use the archive in the adjacent evidence directory, read-only.

| Calculation | New output | Inputs beyond the proof and scripts |
|---|---|---|
| cm.py | class.json, cm.log | Final comparison only with packets.json |
| modular.py | modular.json, modular.log | Five integral values derived separately by cm.py |
| horizontal.cpp | horizontal.tsv | None |
| vertical.py | invariant.json, mixed.tsv, vertical.log | horizontal.tsv. Final comparison only with the three h*.out files and moments.json |
| beta.py | beta-recovered.json, beta.log | mixed.tsv, T2/T3/T5/T293, span73.json, sums.json. Final comparison with beta.json |

The nine columns of horizontal.tsv are \(a,b,m,n,\#\mathrm{candidates},\#\mathrm{unique\ obstructions},H_{73}(n),\sum_{v\ne73,q} f_q(v)H_v(n)\bmod q,A(n)\bmod q\). The seventh is the exact length before the Fermat factor.

The ten columns of mixed.tsv are \(a,b,m,A(m),A(mq),A(mq^2),A(m)-2A(mq)+A(mq^2),d_a^tS_m d_b,\mathrm{vertical},h(G_a,T_mG_b)/q\). Column eight is the integer scalar in geometric coordinates, equivalently with the Gram matrix inserted in invariant coordinates. The other columns from four onward are reduced modulo 293. The column vectors and \(S_n\) in invariant.json use the invariant basis of HEIGHT.md §5.

The files class.json and modular.json use opposite coefficient orders, as indicated in CM.md. The former lists ascending powers of \(X\) and the latter descending powers of \(Y\).
