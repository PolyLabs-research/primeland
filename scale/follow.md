# Second pass over unresolved 512-position blocks

Exploratory follow-up chosen after the mean results and part of the exhaustive timing, before seeing the 512-block results. Divide each unresolved block into pieces of 64 positions. Apply the same rise and fall enclosure again. If the whole piece lies in one tail, add its length to that tail, recording it separately from starts certified clear of both. Inspect only the remaining pieces step by step. Compare the final counts with exhaustive scans on every case. Include these tests in the elapsed times.

The first vector reference streams large repeated arrays. Also try advancing the full set of phases in shorter tiles for better cache reuse. Compare with the faster exhaustive implementation on each grid. These tests are additional to the original comparison.
