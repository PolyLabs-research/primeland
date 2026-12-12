# Follow-up at width p

The original width-p data show strong suppression relative to the global shuffle, but large pattern-to-pattern departures in both directions from independent shuffles of the local cycles. The previous keep-p control agrees exactly with the two-cycle shuffle at this width because the window covers p once. At width q the keep-p control often follows the observations more closely. This motivates the reverse control at width p.

A window covers every residue of p, but only a segment of q. Compute the exact histogram of v, the number surviving in that segment of q. Conditional on v, randomising the p cycle gives the intersection law Hypergeometric(p,A,v). Average its two tails over all q starts. This preserves the larger cycle in full.

Freeze this prediction before evaluating the reverse control. On fresh cases, keeping q will reduce the mean absolute error of predicted tail frequencies across both tails by at least half compared with shuffling both cycles. Use equal weight per pattern and tail. Report both errors by scale and by tail as well. This is a test of the frequency estimates at the global cutoffs, not a test that actual alignments are uniform.

Use eight new prime pairs per size band at 10^8, 10^9, 10^10 and 10^12. For each SS, SN, NS class use two distinct products with the same remainder modulo q but different remainders modulo p. Use independent samples of 262,144 starts on each, and the original definition of the two thresholds. Measure the variation between these paired observations. No model fitting or removal of cases. Reject any prime previously used or used in a previous fresh pair.
