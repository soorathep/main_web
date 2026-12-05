---
title: "Keeping the Record: Raw Data, Pre-submission Checks, and What a Corrigendum Taught Us"
date: 2026-12-05 22:00:00 +0700
description: "Why our lab keeps every raw file, how a result is checked before it leaves the group, and what we learned from correcting one of our own papers."
tag: Perspective
kind: essay
series: "The Craft of Research"
image: /img/og/keeping-the-record.jpg
---

A published figure is not the end of an experiment. It is a claim that other people will build on. A student in another country may use our capacity values as a baseline. An industry partner may decide whether to scale a material on the strength of one stability plot. A reviewer may trust a mechanism because the spectra appear consistent. Each of these readers assumes that the figure can be traced back to something real, and that someone in our group could show them how.

This essay describes how we try to earn that trust. It covers three things: why we keep raw data, how a result is checked before submission, and what we learned when one of our own papers needed a correction.

<figure>
  <a href="{{ site.baseurl }}/img/essays/path-of-a-result.svg"><img src="{{ site.baseurl }}/img/essays/path-of-a-result.svg" alt="The path of a result in our group: raw data, deposit of data and code on Zenodo during writing, analysis by script, figure, audit by a second person, and publication, with a return path from publication to the raw data for checks and corrections." width="640" height="430" loading="lazy"></a>
  <figcaption>The path of a result in our group. Every value in a paper must trace back to the raw data, and after publication anyone can check it against the deposited data and code.</figcaption>
</figure>

## Why we keep raw data

Every figure in a paper is a reduction. A galvanostatic cycling plot condenses thousands of data points into a few curves. An impedance fit replaces a spectrum with a handful of circuit parameters. Each reduction involves choices: which cycles to show, which mass to normalise by, which model to fit. The raw file is the only place where those choices can be checked or reversed.

Our rule is short: **no raw data, no result.** A value, figure or claim that cannot be traced to its raw files does not appear in a thesis, a manuscript or a report from this group.

We keep raw data for four practical reasons.

1. **To answer questions.** Reviewers, readers and collaborators ask how a number was obtained. The honest answer is the original file and the steps applied to it.
2. **To find errors.** When a value looks wrong, the first step is to return to the instrument output. Without it, an error cannot be located, only suspected.
3. **To reanalyse.** Methods improve. Impedance data recorded years ago can be re-examined with distribution-of-relaxation-times analysis today, but only if the original spectra still exist.
4. **To pass work on.** Students graduate. The next student should be able to continue a project from files, not from memory.

We now deposit the code and raw data behind our papers on [Zenodo](https://zenodo.org) while the manuscript is being prepared. Each deposit receives its own DOI, so the data are fixed before the paper is written around them. The purpose is simple: after publication, anyone can check our results against the data and code behind them. We welcome readers who do, and we would rather hear about a problem than have it go unnoticed.

Our open analysis guides on the [Resources]({{ site.baseurl }}/resources/) page (galvanostatic cycling, cyclic voltammetry, EIS and DRT, GITT and PITT) follow the same principle: each starts from the raw export and records every processing step in a script, so that the path from file to figure can be repeated.

## How a result is checked before submission

Most errors in published papers are not fraud. They are copy-and-paste slips, a wrong active mass, a mislabelled panel, an axis that was rescaled in one figure but not in another. These are ordinary mistakes, and ordinary checks catch most of them. Before a manuscript leaves the group, we work through the following questions.

- **Can every figure be traced to raw files?** Each panel should map to named data files and the script or procedure that produced it.
- **Has someone other than the first author re-plotted the key results?** A second pair of eyes, working from the raw files rather than the finished figure, catches problems the author no longer sees. This is now a standard step in our group.
- **Are normalisations and units consistent?** Specific capacity, areal capacity, current density and mass loading must agree between the text, figures, tables and Supporting Information. Our [battery reporting checklist]({{ site.baseurl }}/resources/#battery-checklist) lists the values a reader needs to judge a cell result.
- **Are replicates reported honestly?** The number of cells or samples behind each result should be stated, and a representative curve should be representative, not the best one. Our minimum is three cells for each reported result.
- **Are images unaltered beyond uniform adjustments?** Brightness and contrast may be adjusted across a whole image. Nothing may be added, removed, or selectively enhanced.
- **Has every author seen and approved the final version?** Authorship follows the [ICMJE criteria](https://www.icmje.org/recommendations/browse/roles-and-responsibilities/defining-the-role-of-authors-and-contributors.html): a substantial contribution to the work, involvement in drafting or critical revision, approval of the final version, and agreement to be accountable for it. Each listed author should be able to explain the part of the paper they contributed.

These checks take time. They are also much cheaper than a correction.

## What a corrigendum taught us

In 2026 we published an operando study of intergrowth-driven stabilisation in MnO<sub>2</sub> cathodes for wet nonaqueous zinc-ion batteries in the *Journal of Power Sources* [[1]](https://doi.org/10.1016/j.jpowsour.2026.240742). In December 2026 we published a corrigendum to it [[2]](https://doi.org/10.1016/j.jpowsour.2026.241942).

The error was in one panel, Fig. 2j, which reported the apparent Zn<sup>2+</sup> diffusivity obtained from GITT data with the Weppner–Huggins relation. Two mistakes in the calculation spreadsheet combined. A length term in the equation, which must be squared, was not squared; this alone inflated the diffusivity about a thousand-fold. The voltage change during each pulse also included the ohmic (IR) drop, which pushed the values slightly the other way. The published values were therefore about three orders of magnitude too high.

The corrected diffusivity ranges from 9.3 × 10<sup>−15</sup> to 1.3 × 10<sup>−9</sup> cm<sup>2</sup> s<sup>−1</sup> for δ-MnO<sub>2</sub> and from 8.7 × 10<sup>−13</sup> to 4.4 × 10<sup>−10</sup> cm<sup>2</sup> s<sup>−1</sup> for I-MnO<sub>2</sub>. Only the absolute values changed. The trend during discharge, the comparison between the two cathodes and the conclusions of the paper are unchanged. The corrigendum also states the GITT conditions in full, which the original Methods section did not.

We found the error ourselves. While writing a tutorial review on GITT, we reused the original data from this paper as a worked example. Recalculating it from the start, for readers who would follow every step, exposed the mistake. Explaining a method to others turned out to be the strictest check of our own use of it.

Four lessons stay with us.

**A units check would have caught it.** Diffusivity has units of cm<sup>2</sup> s<sup>−1</sup>. Carrying units through the calculation, or comparing the result with typical values for similar materials, exposes a missing square immediately. A number a thousand times larger than expected deserves a second look before it is plotted.

**A spreadsheet shows numbers, not the equation behind them.** A short script that writes the equation in one readable line is easier for a second person to check. This is why the analysis guides on our [Resources]({{ site.baseurl }}/resources/#gitt-pitt) page are built around scripts rather than spreadsheets.

**Methods should let a reader repeat the calculation.** Pulse current and duration, relaxation time, electrode area, active mass and molar volume all belong in the paper. Reporting them fully allows a reader, or ourselves, to check any derived quantity.

**Raw data make a correction possible, and a correction belongs in the open.** Because the original GITT files and electrode masses were kept, the values could be recalculated rather than merely withdrawn. We list the corrigendum next to the original paper on our [Publications]({{ site.baseurl }}/publications/) page, so that a reader who finds one also finds the other.

The correction also changed our routine. We now audit both the raw data and the code used for every calculation, not only the finished figure. A figure can look right while the formula behind it is wrong; only the code shows which.

We would prefer never to issue a correction. But a group that never corrects anything is not necessarily a group that never makes mistakes. What matters is that errors are found, reported promptly and fixed openly.

## What this means if you work with us

These standards are not meant to make research slower or more anxious. They are meant to make results durable, so that a student's thesis, a collaborator's project or a partner's investment rests on something that will hold.

If you join the group as a student or postdoc, you will be taught these habits from the first experiment, and you will be supported when a result does not turn out as hoped. A negative result recorded honestly is more useful to us than a positive one that cannot be traced. If you collaborate with us from academia or industry, you can expect the same: data behind every claim, open discussion of limitations, and corrections when they are needed.

If this is how you like to work, we would be glad to hear from you. See [Join Us]({{ site.baseurl }}/join/) or [Industry]({{ site.baseurl }}/industry/).

## References

1. W. Kao-ian, P. Tangthuam, M. Gopalakrishnan, P. Kidkhunthod, S. Wannapaiboon, W. Limphirat, J. Padchasri, N. Aubert, G. Ciatto, R. Pornprasertsuk, J. Qin, S. Kheawhom. Operando elucidation of intergrowth-driven stabilization in MnO<sub>2</sub> cathodes for wet nonaqueous zinc-ion batteries. *J. Power Sources* 689 (2026) 240742. [doi:10.1016/j.jpowsour.2026.240742](https://doi.org/10.1016/j.jpowsour.2026.240742)
2. W. Kao-ian, P. Tangthuam, M. Gopalakrishnan, P. Kidkhunthod, S. Wannapaiboon, W. Limphirat, J. Padchasri, N. Aubert, G. Ciatto, R. Pornprasertsuk, J. Qin, S. Kheawhom. Corrigendum to "Operando elucidation of intergrowth-driven stabilization in MnO<sub>2</sub> cathodes for wet nonaqueous zinc-ion batteries". *J. Power Sources* 700 (2027) 241942. [doi:10.1016/j.jpowsour.2026.241942](https://doi.org/10.1016/j.jpowsour.2026.241942)
3. International Committee of Medical Journal Editors. [Defining the Role of Authors and Contributors](https://www.icmje.org/recommendations/browse/roles-and-responsibilities/defining-the-role-of-authors-and-contributors.html).
