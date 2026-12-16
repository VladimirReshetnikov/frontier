"""Independent count of integer shifts in the new finite band."""
from itertools import combinations
width = 20
shapes = 0
count = 0
for a, b, c in combinations(range(1, width + 1), 3):
    for d in range(1, width + 1):
        shapes += 1
        count += ((1 << 76) * (1 + a + b + c + d)**2) - (c + 1)
assert (shapes, shapes * 63, count) == (
    22800, 1436400, 3396341086052594020554846645300)
print(shapes, shapes * 63, count)
