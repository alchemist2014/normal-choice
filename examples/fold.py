from math import acos, degrees, hypot

def angles(faces):
    assert all(min(y, z) >= 0 and y + z > 0 for y, z in faces)
    def priority(i):
        y, z = faces[i]
        return (6 + y)**2 + (6 + z)**2
    def score(i):
        y, z = faces[i]
        return degrees(acos(y / hypot(y, z)))
    first = min(range(len(faces)), key=priority)
    return score(first), score(len(faces) - 1)

a, b = angles([(0, 2), (10, 0)])
c, d = angles([(2, 2)])
assert a > c and b < d
print(round(a), round(b), round(c), round(d))  # 90 0 45 45
