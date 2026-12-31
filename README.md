# What is it?

This repository provides the Python and SageMath implementation for case-checking and finding counterexamples/special cases used in the paper: [Extinction thresholds in a graph-based model of HIV infection dynamics](https://arxiv.org/abs/2608.00340).

The code is organized into two primary Jupyter notebooks.

## Extinction Intervals

This notebook calculates all extinction values for connected graphs up to $n = 9$ vertices and saves the processed graph data.
```python
maxN = 9
ConnectedGraphs = []
ExtinctionMarks = []
for n in range(2, maxN + 1):
    pair = Parallel(n_jobs = joblib.cpu_count())(delayed(get_intervals)(G) for G in tqdm(SageGraph(n)))
    for gr, em in pair:
        ConnectedGraphs.append(gr)
        ExtinctionMarks.append(em)
```
Next, it determines the number of extinction intervals per graph and groups them into a frequency list where index $k$ corresponds to the number of graphs with $k$ extinction intervals.
```python
GraphsByIntevals = [[] for i in range(maxN)]
Intervals = [0 for i in range(maxN)]
for i, GList in tqdm(enumerate(ExtinctionMarks)):
    nIntervals = count_intervals(ExtinctionMarks[i])
    Intervals[nIntervals] += 1
    GraphsByIntevals[nIntervals].append(i)
print(Intervals)
```
Finally, the notebook isolated and displays the unique graph in the dataset that exhibits $3$ distinct extinction intervals.

## Theorem 3.1

This notebook computes the extinction times for flag graphs under the parameter constraints 

  $$2 \le k \le 8 \quad \text{and} \quad R = k + 1,$$

we recommend reading the paper for more details.

As proved in the paper, the value of $k$ does not impact the resulting extinction time. You can use this notebook to verify the computed values against Table 4 in the manuscript, or extend the calculations to higher values of $k$.
