# Voice Revision Log: report.Rmd
*2026-11-17 17:13 PST*

Prose in `report.Rmd` was revised toward the `/use_rgtvoice` register.
The stricter 'Short, simple sentences' rule was applied: one idea per
sentence, 15 to 20 words as the target, 25 as the ceiling, subordinate
clauses split into separate sentences with a plain connective, and the
common word preferred over the Latinate one. Changes are in the
working tree only; nothing was staged, committed, or rendered.

## Kinds of changes made

- Split long, multi-clause sentences into two to four shorter ones,
  carrying the logic with a signpost ('That is,', 'As a result,',
  'However,', 'The reason is that', 'Then').
- Recast 'When X, Y' and 'where/which' constructions as 'Suppose X.
  Then Y.' or as separate sentences.
- Replaced Latinate verbs with common ones ('demonstrated' to
  'showed', 'provided' to 'gave', 'produce' to 'give'; 'invoking'
  removed).
- Changed 'we believe' to 'In our view' (Discussion).
- Added one 'Unfortunately,' (Limitations, unverified random-intercept
  claim) and 'We shall' in the 'Present study' aim.
- Split three long paragraphs (Results Setting 2; Discussion
  Condition 2; Reproducibility) into two paragraphs each at a topic
  change. No headings were added, removed, or renamed.
- Future research item 5: removed two `---` em dashes (global rule)
  by recasting the item as three sentences. Items 1 to 4, 6, and 7
  were split into shorter sentences.
- Spelling 'equally-spaced' changed to 'equally spaced'.

In total, 78 diff hunks (about 30 Edit operations). A token check
against `HEAD` confirmed that every cite key, inline R expression,
and number in the file is unchanged, and no line in a code chunk,
display equation, or the YAML header changed.

## Passages deliberately left alone

- **Abstract** (YAML `abstract:`): excluded by the skill and the task.
- **Code chunks, chunk options, table and figure captions** (captions
  live in chunk code): out of scope.
- **Display equations and inline math**: unchanged.
- **ADEMP bullet list** (Methods) and the two-item 'Present study'
  list, plus the four-item 'record:' list: already terse,
  enumeration-style entries where the voice rules do not apply.
- **Keywords line**: not prose.
- **Substantive claims flagged in the referee report** were preserved
  as written, including: the Appendix A identity argument (M1), the
  'attributable to Monte Carlo error' sentence (M3), the
  revision-history passages (M4), the 'random effects are not
  contributing additional information' paragraph (M6), the
  'time-by-covariance' typo, the plain-text 'Lu et al. 2010'
  citation, and the group-first subscript notation. Fixing these is a
  separate decision.
- Several sentences remain between 20 and 25 words where a further
  split would separate a citation from its claim or break up a
  hedge.
