"""Generate entropy-depth exclusions with the shared quotient search."""
from subprocess import check_output

from separation import critical_weight, entropy_depth

FIELDS = "m,k,h,target,cut,weight,width,labels,last,peak,nodes,largest,witness"


def cases():
    for m in range(1, 89):
        k = critical_weight(m)
        yield m, k, entropy_depth(m, k), 4 if m == 52 else 12, 0, 0


def search(*params):
    return check_output(["build/bin_occupancy", *map(str, params)], text=True).strip()


if __name__ == "__main__":
    print(FIELDS)
    for args in cases():
        print(search(*args), flush=True)
