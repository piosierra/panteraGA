# The structure rules

After the classifier has given each consensus a homology call, `stats_tes` decides which elements are accepted
(`pass` in the stats file) and may change their class. This page lists the rules in the order they run, with the
`reason` each one writes, the thresholds it reads (`rules_cfg`, `na_cfg` and `tsd_cfg` at the top of `panteraGA`)
and the observation that led to it.

Three things to keep in mind when reading or changing them:

- **Later rules overwrite earlier ones.** The `reason` in the stats file is the last rule that decided. The order
  below is the order in the code.
- **Every observation quoted here comes from the genomes the rule was developed on.** It says why the rule exists,
  not that its threshold is right for every genome. `scripts/rule_coverage.R <run folder> ...` counts the elements
  each rule decides in a set of runs: a rule that decides in one run only, or for a handful of elements, has little
  support.
- **A rule can be tried without rerunning anything.** A run made with `-d` can be replayed with `-S` (the rules
  only, seconds to minutes), so a changed threshold can be compared on every run kept.

Words used below: *gap* is the distance from a terminal repeat to the end of the element; a repeat is *at the ends*
when both gaps are below `end_gap` (8 bp). *High*, *low* and *weak* are the classifier's confidence in its call.
*TSD confidence* is the fraction of copies with the TSD. A TSD is *usable* when most copies are not in a short
tandem repeat (`tsd_cfg$tandem_frac`) and its motif is not itself a homopolymer or microsatellite.

## 1. Before the rules

| Step | What it does | Thresholds |
|---|---|---|
| Orientation | By the strand of the protein call; otherwise by the longest ORF. An element without a protein call that sits inside one oriented by its protein takes that element's strand | |
| Tails | A polyA or short tandem repeat of at least `-p` bp at either end | `-p` |
| Self-matches | One BLAST of all elements against each other gives, per element: the terminal repeat nearest the ends (direct: LTR; inverted: TIR), the longest direct self-match (`maxTR`) and the longest inverted one (`maxIR`) | `self_rep_min` |
| Duplicates | Of two elements nearly identical over nearly all their length, one is removed before any rule: the one with the weaker call, then the smaller cluster. It is removed only if the other stays | `dup_cover`, `dup_ident`, `dup_len_diff` |
| 3'-anchored relatives | Shorter elements that match the 3' end of a longer one, as 5'-truncated LINE copies do. The longer one counts them (`tr3_relatives`); a relative of a LINE or PLE is its fragment (`fragment_of`) | `anchor_cover`, `anchor_ident`, `anchor_end` |
| Terminal TIR finder | Where BLAST found no terminal repeat, one away from the ends, or an inverted repeat over most of the element, a test for a short TIR at the ends. A significant one replaces the structure | `tir_check_gap`, `tir_max_p`, `pal_frac` |
| Palindromes, tandem arrays | An inverted repeat over more than `pal_frac` of the element is a palindrome, not a TIR. `self_structure` records tandem arrays and palindromes | `pal_frac`, `self_tandem_cover`, `self_tandem_period`, `self_pal_cover` |

Why:

- Orientation by protein: the longest ORF can be on the other strand (19 of 758 protein calls in a salamander
  library). Orientation by container: solo LTRs and 3' ends of LINEs were otherwise on a random strand (7 elements
  reversed relative to RepBase in five *D. melanogaster* genomes).
- Duplicates removed pairwise lost both ends of a chain A-B-C: in 15 genome sets, 390 of 755 duplicates had no
  near-identical element left.
- The 3' end of the container is measured from the start of its tail, because copies of one family differ in tail
  length.

## 2. Rules that accept by class and structure

Every element starts as rejected with the reason `no rule accepts it`.

| Reason | Applies to | Condition | Thresholds |
|---|---|---|---|
| `LINE: long ORF, with a tail or no terminal repeat` | LINE | Longest ORF above `line_min_orf`, and a 3' tail, or no terminal repeat, or a self-match away from both ends, or 3'-anchored relatives | `line_min_orf`, `line_inner_gap` |
| `DIRS: long ORF` | class with DIRS | Longest ORF above `dirs_min_orf` and length below `dirs_max_len` | `dirs_min_orf`, `dirs_max_len` |
| `Ngaro: long ORF`, `Viper: long ORF` | LTR/Ngaro, LTR/Viper | The same: like DIRS, tyrosine-recombinase elements that make no TSD and have no plain LTRs. (The classifier has no Viper model yet, so no element is called LTR/Viper today) | `dirs_min_orf`, `dirs_max_len` |
| `Crypton` | class with Crypton | None: any Crypton call | |
| `PLE: tail or terminal repeats` | PLE | A 3' tail, or direct repeats at the ends longer than `ltr_min_len`, or 3'-anchored relatives when no PLE with a protein call covers the element | `ltr_min_len`, `sim_cover`, `sim_ident`, `sim_min_len` |
| `SINE: short` | SINE | Shorter than `sine_max_len` | `sine_max_len` |
| `LTR: terminal LTRs` | LTR | Direct repeats at the ends longer than `ltr_min_len` | `end_gap`, `ltr_min_len` |
| `DIRS: split direct repeats` | LTR/Ngaro, LTR/DIRS, not yet accepted | A direct repeat at one end whose copy ends `split_gap_min` to `split_gap_max` bp before the other end | `split_gap_min`, `split_gap_max` |
| `DIRS: inverted terminal repeats` | LTR/DIRS, not yet accepted | Inverted repeats of `dirs_itr_min` to `dirs_itr_max` bp within `dirs_itr_gap` of both ends | `dirs_itr_min`, `dirs_itr_max`, `dirs_itr_gap` |
| `reclassified as LTR: matches an LTR element` | Unknown | A BLAST hit reaching both ends of the Unknown or of an LTR element accepted by its LTRs. Takes that element's class | `end_gap` |
| `DNA: TIRs` | DNA | Inverted repeats at the ends (from BLAST or the TIR finder), not a palindrome | `end_gap`, `pal_frac` |
| `reclassified as DNA: matches a DNA element` | Unknown | A BLAST hit reaching both ends of the Unknown and of a DNA element accepted by its TIRs. Takes that element's class | `end_gap` |
| `RC` | RC | None: any RC call, weak ones included | |

Why:

- PLE relatives: in a moth library, 73 of 94 weak PLEs accepted on relatives alone were 3' fragments of a family
  already in the library.
- Split direct repeats: accepted Ngaro of a toad have gaps of 340-794 bp (the limit was 600).

Three of these rules have no structural condition (`Crypton`, `RC`, and `SINE: short` apart from length), so a
weak call is enough for them.

## 3. Accepted on the homology call

| Reason | Applies to | Condition | Thresholds |
|---|---|---|---|
| `<class>: <evidence> call` | Any class but Unknown, not accepted above | A high or low call, with evidence that the consensus ends where the element does: a usable TSD in at least `call_tsd_conf` of the copies, or for LINE, PLE and SINE a 3' tail or 3'-anchored relatives. Not a low call of a LINE, LTR or PLE class on an element shorter than `low_call_min_len` | `call_tsd_conf`, `low_call_classes`, `low_call_min_len` |
| `no rule accepts it; <evidence> call without evidence of the element's ends (TSD, tail)` (rejects) | The same, without that evidence | | |

Why: structure rules alone rejected classified elements that fail a length or position test (in 14 genome sets, 32
of them: 18 LINEs with ORFs of 381-1473 nt, 7 Ngaro, 2 Gypsy with 84-90 bp LTRs...). A short fragment with one low
domain is not enough (a 267 bp "DIRS" with a 45 nt ORF).

Evidence of the ends: a protein inside says what the sequence is, not that it is one whole element. In 89
*D. melanogaster* genomes, 236 elements were accepted on the call alone. Against the 127 curated families, 7 were
full-length (4 of them with a TSD, a tail or 3' relatives) and 140 were mosaics of several elements or pieces with
other sequence, among them 41 of the 45 accepted elements over 12 kb. None of the 146 LTR elements was a
full-length family. In four runs of two genomes the same condition rejects 1 to 10 elements each.

## 4. Unknown elements

| Reason | Condition | Thresholds |
|---|---|---|
| `Unknown: many loci` | Found at more than `unknown_min_loci` insertion sites (the same insertion in several genomes counts once), and not flagged as ncRNA | `unknown_min_loci` |
| `LTR structure, mostly tandem repeat` (rejects, any class) | Direct terminal repeats, and a direct self-match longer than the element divided by `self_rep_ratio` and than `tandem_ltr_max` | `self_rep_ratio`, `tandem_ltr_max` |
| `Unknown to LTR: TG..CA ends and TSD` | Starts with TG, ends with CA, and a usable TSD of `ltr_tsd_min` to `ltr_tsd_max` bp in at least `tgca_tsd_conf` of the copies. Becomes LTR | `ltr_tsd_min`, `ltr_tsd_max`, `tgca_tsd_conf` |
| `Unknown to DNA: TIRs` | Inverted repeats at the ends. Becomes DNA | `end_gap` |
| `Unknown to LTR: terminal LTRs and TSD` | Direct repeats longer than `unknown_ltr_min_len` at the ends, a usable TSD of LTR length in more than `unknown_tsd_conf` of the copies, and not mostly a repeat of itself. Becomes LTR | `unknown_ltr_min_len`, `unknown_tsd_conf` |
| `Unknown to LTR: TG..CA near the ends and TSD` | TG within `tgca_near` bases of the start and CA within `tgca_near` of the end, with the TSD of the TG..CA rule in at least `tgca_near_tsd_conf` of the copies. Becomes LTR | `tgca_near`, `tgca_near_tsd_conf` |
| `Unknown: long ORF and TSD` | Still `no rule accepts it`, a longest ORF of at least `unknown_min_orf` nt and a usable TSD in at least `unknown_orf_tsd_conf` of the copies | `unknown_min_orf`, `unknown_orf_tsd_conf` |

Why:

- Many loci replaced a cut-off on cluster sizes that moved between runs and grew with the number of genomes.
- TG..CA comes before the TIR rule: such elements have short inverted repeats and had become DNA. In 14 genome
  sets, 11 of 13 matched RepBase LTR consensi. One third of the copies is enough with TG..CA exactly at the ends
  (12 old solo LTRs in 16 genome sets, none DNA).
- TG..CA near the ends: consensus edges can be 1-3 bp off (53 Unknowns in 15 genome sets, the 26 with a database
  match all LTR).
- Long ORF and TSD: 11 elements in 14 genome sets (8 in a planarian, 2 of 8.3 kb in a snail).
- Unknowns are never made SINE by structure: SINEs come from the classifier's models only.

## 5. Partners by shared termini

An Unknown whose two termini are those of a classified element of the same run (the partner) takes the partner's
class (`na_cfg`).

| Reason | Condition | Result |
|---|---|---|
| `non-autonomous: termini of <partner>` | The partner's edges and its terminal repeat at high identity (`term_ident`, `ltr_ident`) | Partner's class with `-NA`, accepted |
| `non-autonomous (low termini identity): termini of <partner>` | Shared termini at lower identity | Partner's class with `-NA`, accepted, as a low-confidence call |
| `solo LTR of <partner>` | The element is the partner's LTR alone (up to `solo_max` times its length) | Partner's class, rejected |
| `internal deletion of <partner>` | Shares both termini with a longer LINE | Partner's class, rejected |

Order: calls to LTR, PLE and LINE partners first; then solo LTRs of the non-autonomous LTR elements just called;
calls to a DNA partner last, and only for elements still Unknown or DNA (or made LTR by terminal repeats alone when
the partner has a protein call).

Why: the termini of an LTR (TG..CA, short inverted repeats) can match those of a DNA element, and confirmed solo
LTRs had become DNA `-NA`. In a snail, Gypsy-NA elements share only the LTR edges of their partners, and 13 solo
LTRs of them had been accepted.

## 6. Ends and TSD of a DNA superfamily

The superfamily of an element's ends is the classifier's (TIR end models) or, failing that, that of the DNA element
whose first and last `ends_len` bases it matches at `ends_ident`. The TSD confirms it when it is that
superfamily's, in at least `ends_tsd_conf` of the copies (`ends_tsd_conf_many` with more than `ends_tsd_many`
loci). Applies to elements with no partner call that were not made LTR.

| Reason | Condition | Result |
|---|---|---|
| `DNA: <superfamily> ends and TSD` | Unknown, or DNA without a superfamily, with the ends and the TSD | Superfamily with `-NA`, accepted |
| `non-autonomous DNA: <superfamily> ends and TSD, <class> inside` | Another class, with the ends and the TSD | Superfamily with `-NA`, accepted |
| `non-autonomous DNA: <superfamily> ends, <class> protein inside` | Another class, the classifier's ends, no usable TSD | Superfamily with `-NA`, accepted |
| (note `ends_tsd_conflict` in `homology_notes`) | The classifier's ends and a strong TSD of another superfamily | Call kept |

Why: termini alone are not enough (many superfamilies share their first bases), but ends and TSD together outweigh
what is inside: a hAT MITE of 2,420 loci sat in a DIRS consensus in a toad, and 7 hAT elements were called LINE on
a reverse transcriptase alone in a snail.

## 7. Rules that reject

| Reason | Condition | Thresholds |
|---|---|---|
| `LINE: long with little coding sequence (chimera or segmental duplication?)` | LINE longer than `line_long_len` whose longest ORF covers less than `line_long_orf_frac` of it | `line_long_len`, `line_long_orf_frac` |
| `SINE, mostly tail (microsatellite)` | SINE whose tails are more than `sine_max_tail` of it. Becomes Simple_repeat | `sine_max_tail` |
| `too many Ns` | More Ns than `-c` of the length; `ns_call_factor` times that with a high or low call | `-c`, `ns_call_factor` |
| `tandem array (satellite)` | No homology call, a direct self-match over `satellite_cover` of the element, and no TSD in `satellite_tsd_conf` of the copies. Becomes Satellite | `satellite_cover`, `satellite_tsd_conf` |
| `microsatellite` | No homology call, flagged both tandem and low complexity by the classifier. Becomes Simple_repeat | |
| `LINE, mostly a repeat of itself (maxTR)` | LINE with a direct self-match longer than its length divided by `self_rep_ratio` | `self_rep_ratio` |
| `terminal repeats with protein domains` | Accepted, with direct repeats at both ends that carry more than `rep_domain_frac` of a protein domain of the classifier: each repeat is itself an element, so the consensus spans two insertions | `rep_domain_frac`, `end_gap` |
| `too few copies in every genome (-e)` | Fewer than `-e` copies in every genome. Exempt: an element with a high or low call that a structure rule accepted (not the call alone) and with a usable TSD in at least `few_copies_tsd_conf` of the copies | `-e`, `few_copies_tsd_conf` |
| `contained in <container>` | Covered by one hit of a longer accepted element (tails apart). Two versions of one element (lengths within `red_len_diff`) need `contain_cover` of the shorter at `contain_ident`; a piece (shorter by more than that) needs `contain_piece_cover` at `contain_piece_ident`. The container is a LINE, LTR, PLE or RC element; a SINE or Unknown container holds only pieces found at no more loci than itself, and one without a homology call holds none with a call. Also an Unknown that is a 3' fragment of an accepted LINE or PLE. Takes the container's class | `contain_cover`, `contain_ident`, `contain_piece_cover`, `contain_piece_ident`, `contain_classes`, `contain_longest_classes` |
| `redundant with <element>` | Two accepted elements nearly identical over nearly all their length (`red_ident`; `red_ident_low` when both are DNA or both DIRS, `red_low_classes`): the one with the weaker call, then the longest ORF shorter by `red_orf_diff` or more, then fewer loci, then the smaller cluster | `red_cover`, `red_ident`, `red_ident_low`, `red_low_classes`, `red_orf_diff`, `red_len_diff` |

Also here, without changing acceptance:

- **Class by similarity** (`; class by similarity to <element>` added to the reason): an element still Unknown, or
  DNA by its TIRs alone, covered over `sim_cover` by one classified element takes its class. A SINE covered over
  `sim_cover_sine` by an accepted TIR element takes that class.
- **Nested insertions**: an element with evidence of a class of its own, inside a longer element of another class,
  is not contained; the longer one lists it (`nested`).
- **Whole elements are not contained**: an element with terminal repeats of its own at both ends (LTRs or TIRs)
  is a whole insertion. A longer element that holds it in one piece holds an insertion of it or is a mosaic; the
  longer one lists it (`nested`). In 89 *D. melanogaster* genomes, 14 such elements had been rejected as
  contained, 10 of them full-length curated families (roo at 461 loci, Transpac at 365), inside mosaics of 2-3 loci.

Why:

- Long LINEs: mouse "L1s" of 24-25 kb with ORFs of 333-684 nt, a 15 kb bird "CR1" with 12% ORF.
- Ns with a call: full-length L1s with 2-2.2% Ns were rejected in a toad.
- Microsatellites: in an octopus, 40 accepted elements were (TA)n, (CA)n... arrays (the self-complementary (TA)n
  looks like a TIR).
- `-e` exemption: in five *D. melanogaster* genomes the rule rejected 12 elements with a high call, 11 of them
  curated families, each one copy per genome at 2-4 loci. Exempting every element with a call was too wide: with
  89 genomes it covered 306 of 587 accepted elements, 186 of them mosaics, pieces with other sequence or without
  a match in the curated families. With many genomes, three copies can be one structural variant seen in three
  genomes. A structure rule and a TSD keep the exemption for whole insertions. Known cost: an element that
  cannot have a TSD or terminal repeats (a Helitron) is not exempt.
- Containment without tails: L1 3' fragments with a longer polyA than their container's escaped it in human.
- Redundant at 98%, not 95%: at 95% a moth library lost 23% of its accepted elements, subfamilies included.

## 8. Changing a rule

1. Keep `-d` runs of several unrelated genomes (their `rules_replay/` folders are enough).
2. Change the rule or threshold and replay each run with `-S` into a new folder.
3. Compare the stats files, and look at every element whose `pass`, class or `reason` changed:
   `scripts/replay_diff.R <before> <after>` lists the elements whose acceptance changed, matched by sequence.
   Where a curated library of the species exists, `scripts/score_library.R <run folder> <library.fa>` scores the
   run against it (full-length, fragment or variant, mosaic...) and `replay_diff.R -s` (with `-r <the run that was scored>` when that is not the first of the two) says what the change
   removes in those terms, and which families it leaves without a full-length element.
4. Run `scripts/rule_coverage.R` on the replays to see how many runs the rule decides in.

A change that only helps the genome it was found on is a reason to look for the general property behind it (a TSD,
a terminal structure, a number of independent insertions) and not to add a threshold.
