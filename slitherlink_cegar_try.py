"""スリザーリンクの最小ヒント集合を、反例誘導(CEGAR)で求める。

使い方: python slitherlink_cegar.py 問題ファイル

入力(PencilBox形式): 1行目が縦、2行目が横、続いて盤面(ヒントなしは '.')。
元の盤面は、唯一解でなければならない。

考え方(マスターとサブの往復):
  マスター: 「残すヒントの集合 S」を選ぶ。ヒント数を最小化する。
            溜まった条件(cuts)を、すべて満たす最小の S を選ぶ。
  サブ    : S のヒントだけで、元の輪 T 以外の解 X があるか調べる。
            なければ、S が最小(終了)。
            あれば、X と T でヒントの数が食い違うマスの集合 D を、
            「D のうち、どれかは残す」という条件として、マスターに足す。
"""
import sys
from itertools import product

from ortools.sat.python import cp_model

Board = list[list[str]]


def read_board(path: str) -> Board:
    with open(path) as f:
        lines = f.read().splitlines()
    ymax, xmax = int(lines[0]), int(lines[1])
    board = [lines[2 + j].split() for j in range(ymax)]
    for j, row in enumerate(board):
        if len(row) != xmax:
            raise ValueError(f"{j + 1}行目の要素数が{xmax}ではありません")
    return board


def cell_sides(j: int, i: int):
    """マス(j, i)の4辺を、両端の点の組で返す。"""
    return (
        ((j, i), (j, i + 1)),          # 上
        ((j, i), (j + 1, i)),          # 左
        ((j, i + 1), (j + 1, i + 1)),  # 右
        ((j + 1, i), (j + 1, i + 1)),  # 下
    )


def link(edge: dict, p: tuple, q: tuple):
    """点pと点qを結ぶ辺が使われるか(向きは問わない)。0か1の式になる。"""
    return edge[p + q] + edge[q + p]


def build_model(board: Board):
    ymax, xmax = len(board), len(board[0])
    model = cp_model.CpModel()

    def node(j: int, i: int) -> int:
        return j * (xmax + 1) + i

    arcs, skips = [], []
    edge = {}  # (j, i, nj, ni) -> 向き付きの辺のリテラル
    for j, i in product(range(ymax + 1), range(xmax + 1)):
        skip = model.NewBoolVar(f"skip{j}_{i}")      # 通らない点があってもよい
        skips.append(skip)
        arcs.append((node(j, i), node(j, i), skip))
        for dj, di in ((0, 1), (0, -1), (1, 0), (-1, 0)):
            nj, ni = j + dj, i + di
            if 0 <= nj <= ymax and 0 <= ni <= xmax:
                lit = model.NewBoolVar(f"e{j}_{i}_{nj}_{ni}")
                edge[(j, i, nj, ni)] = lit
                arcs.append((node(j, i), node(nj, ni), lit))

    # 同じ辺を両方向に使う(長さ2の輪)ことを禁止する
    for (j, i, nj, ni) in edge:
        if (j, i) < (nj, ni):
            model.Add(link(edge, (j, i), (nj, ni)) <= 1)

    # ヒント: マスの4辺のうち、使われる辺の数
    for j, i in product(range(ymax), range(xmax)):
        if board[j][i] != '.':
            model.Add(sum(link(edge, p, q) for p, q in cell_sides(j, i))
                      == int(board[j][i]))

    model.AddCircuit(arcs)
    # 空の輪は解ではない: 少なくとも1つの点は通る
    model.AddBoolOr([s.Not() for s in skips])
    return model, edge


def used_edges(solver: cp_model.CpSolver, edge: dict) -> frozenset:
    """使われた辺の集合(向きなし。(j, i) < (nj, ni) の順に正規化)。"""
    return frozenset(
        key if key[:2] < key[2:] else key[2:] + key[:2]
        for key, lit in edge.items()
        if solver.Value(lit)
    )


def solve_board(board: Board, forbidden=None, time_limit: float = 60.0):
    """boardのヒントを満たす輪を1つ返す(なければNone)。

    forbidden に輪(辺の集合)を渡すと、その輪だけは解から除く。
    """
    model, edge = build_model(board)
    if forbidden is not None:
        # その輪の辺を、すべて同時には使えない
        model.Add(sum(link(edge, k[:2], k[2:]) for k in forbidden)
                  <= len(forbidden) - 1)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    status = solver.Solve(model)
    if status == cp_model.INFEASIBLE:
        return None
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return used_edges(solver, edge)
    raise RuntimeError("時間切れ(判定不能)")


def find_other_old(board: Board, S: set, T: frozenset):
    """Sのヒントだけを付けた盤面で、輪T以外の解を探す。なければNone。"""
    masked = [[clue if (j, i) in S else '.' for i, clue in enumerate(row)]
              for j, row in enumerate(board)]
    return solve_board(masked, forbidden=T)


def find_other(board, S, T, cand, clue_of, time_limit=10.0):
    masked = [[c if (j, i) in S else '.' for i, c in enumerate(row)]
              for j, row in enumerate(board)]
    model, edge = build_model(masked)
    model.Add(sum(link(edge, k[:2], k[2:]) for k in T) <= len(T) - 1)
    diffs = []
    for (j, i) in cand:
        if (j, i) in S:
            continue                      # Sのマスは食い違えない
        cnt = sum(link(edge, p, q) for p, q in cell_sides(j, i))
        d = model.NewBoolVar("")
        model.Add(cnt != clue_of[(j, i)]).OnlyEnforceIf(d)
        model.Add(cnt == clue_of[(j, i)]).OnlyEnforceIf(d.Not())
        diffs.append(d)
    model.Minimize(sum(diffs))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    status = solver.Solve(model)
    if status == cp_model.INFEASIBLE:
        return None
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return used_edges(solver, edge)
    raise RuntimeError("時間切れ(判定不能)")







def cell_count(es: frozenset, j: int, i: int) -> int:
    """輪esが、マス(j, i)の4辺のうち何本を使っているか。"""
    return sum(1 for p, q in cell_sides(j, i)
               if (p + q if p < q else q + p) in es)


def solve_master(cand: list, cuts: list) -> set:
    """cuts(各々『このうちどれかは残す』)をすべて満たす、最小のヒント集合。"""
    model = cp_model.CpModel()
    keep = {c: model.NewBoolVar(f"keep{c[0]}_{c[1]}") for c in cand}
#    print(cuts)
    for D in cuts:
        model.AddBoolOr([keep[c] for c in D])
    model.Minimize(sum(keep.values()))
    solver = cp_model.CpSolver()
    status = solver.Solve(model)
    if status != cp_model.OPTIMAL:
        raise RuntimeError("マスターが最適解を返しませんでした")
#    print({c for c in cand if solver.Value(keep[c])})
    return {c for c in cand if solver.Value(keep[c])}


def cegar(board: Board, verbose: bool = True):
    """最小のヒント集合Sと、周回数を返す。"""
    cand = [(j, i) for j, row in enumerate(board)
            for i, clue in enumerate(row) if clue != '.']
    clue_of = {(j, i): int(board[j][i]) for (j, i) in cand}

    T = solve_board(board)
    if T is None:
        raise ValueError("元の盤面に解がありません")
#    if find_other(board, set(cand), T) is not None:
    if find_other(board, set(cand), T,cand,clue_of,10.0) is not None:
        raise ValueError("元の盤面が唯一解ではありません")

    cuts = []
    it = 0
    while True:
        it += 1
        S = solve_master(cand, cuts)            # 1. 残すヒントを選ぶ
#        X = find_other(board, S, T)             # 2. 別解があるか調べる
        X = find_other(board, S, T,cand,clue_of,10.0)             # 2. 別解があるか調べる

        if X is None:
            if verbose:
                print(f"周回{it}: S={len(S)}個で別解なし → 最小")
            return S, it
        # 3. Xが食い違うマスの集合D(Sとは重ならない)を、条件として足す
        D = [c for c in cand if cell_count(X, *c) != clue_of[c]]
#        print(D)
        assert D and not (set(D) & S), "Dが空: 元の盤面が唯一解でない可能性"
        cuts.append(D)
        if verbose:
            print(f"周回{it}: S={len(S)}個 → 別解あり, D={len(D)}個, "
                  f"条件{len(cuts)}本")


def main(path: str) -> None:
    board = read_board(path)
    try:
#        print(len(S))
        S, it = cegar(board)
    except ValueError as e:
        sys.exit(str(e))
    total = sum(c != '.' for row in board for c in row)
    print(f"\nヒント {total}個 → {len(S)}個(周回{it}回)")
    print(len(board))
    print(len(board[0]))
    for j, row in enumerate(board):
        print("".join(f"{c if (j, i) in S else '.'} " for i, c in enumerate(row)))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(f"使い方: python {sys.argv[0]} 問題ファイル")
    main(sys.argv[1])
