# Exact mixed-depth floor corrections

All twelve B/C depth-two survivor counts match the supplied record, but seven nominal floor fields differ. Recomputed integer floors at scale 10^9 (strict certified intervals at scale 10^18):

| q | B supplied | B exact | C supplied | C exact |
|---:|---:|---:|---:|---:|
| 5 | 559154000 | 559153855 | 597819000 | 597819245 |
| 7 | 432400000 | 432400046 | 457709000 | 457708636 |
| 11 | 173785000 | 173784749 | 196013000 | 196013132 |
| 13 | 659686887 | 659686887 | 675290484 | 675290484 |
| 17 | 222039302 | 222039302 | 233568169 | 233568169 |
| 19 | 109480722 | 109480723 | 120054928 | 120054928 |

The synthesis statement that all surviving depth-one charge sums exceed 2 is false: B q=17 and q=19 have floors 1938282110 and 1585327255, and C q=19 has floor 1779591907. These are upper capacity sums conditional on compatible intercepts, not existence of a cover. Counts and exact arithmetic can be published as scoped results; original supplied JSON is preserved.
