# 32 Road Networks: Fastest Python Shortest Paths

[![make.fun bounty](https://make.fun/badge/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5.svg)](https://make.fun/c/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5)
[![rank](https://make.fun/badge/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5/TINYIUS/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5/rank.svg)](https://make.fun/c/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5)
[![reward](https://make.fun/badge/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5/TINYIUS/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5/reward.svg)](https://make.fun/c/u-bryanphan-32-road-networks-fastest-python-shortest-38e299b5)

Entry for the make.fun bounty "32 Road Networks: Fastest Python Shortest
Paths": for each of up to 32 directed road networks, report the number of
nodes reachable from the given hubs and the sum of their shortest distances.

Approach (`main.py`, Python standard library only): one-shot integer parsing
of the whole input, edges and heap entries packed into single ints, and an
adaptive exact Dijkstra per graph — a matrix scan for dense small graphs, a
Dial bucket queue for small integer weights (with fallback if distance layers
run sparse), and a binary heap otherwise. Self-loops are dropped while
building adjacency; counting and distance summing happen at settle time with
early exit once every node is settled.
