"""
CP-SATを用いたスリザーリンクソルバー
AIさんに書いてもらったところと、自分で書き足したところが混ざっていて、見にくくてペコン

入力：1行目 縦サイズ、２行目横サイズ、３行目以降、空白マスを '.' として以下の例のように並べたもの
      業界でいうところのpencilbox形式
4
4
0 2 3 . 
1 2 . 2 
2 . 0 3 
. 1 2 2 

出力：pencilbox形式
4
4
0 2 3 . 
1 2 . 2 
2 . 0 3 
. 1 2 2 
0 0 1 0 
0 1 0 0 
0 0 0 1 
1 0 0 1 
1 1 1 0 
0 0 1 1 0 
0 1 0 1 0 
0 1 0 0 1 
1 0 0 1 0 

"""

import sys
from itertools import product
from ortools.sat.python import cp_model

Board = list[list[str]]

def read_board(path: str) -> Board:
    with open(path) as f:
        inputlines = f.read().splitlines()
    ymax = int(inputlines[0])
    xmax = int(inputlines[1])
    tmpboard = [[0 for i in range(xmax)] for j in range(ymax)] ### 
    for p in range(2,ymax+2):
        tmpline = inputlines[p].split()
        j = p - 2
        for i in range(0,xmax):
            tmpboard[j][i] = tmpline[i] ### とりあえず格納してしまう
    return tmpboard


def build_model(board: Board):
    ymax, xmax = len(board), len(board[0])
    model = cp_model.CpModel()

    def node(j: int, i: int) -> int:
        return j * (xmax + 1) + i

    arcs = []
    skips = []
    edge = {}  # (j, i, nj, ni) -> 向き付きの辺のリテラル
    for j, i in product(range(ymax + 1), range(xmax + 1)):
        skip = model.NewBoolVar(f"skip{j}_{i}")      # 通らない点があってもよい
        skips.append(skip)
        arcs.append((node(j, i), node(j, i), skip)) 
        for dj, di in ((0, 1), (0, -1), (1, 0), (-1, 0)): # 各節点から、出てゆく向きで辺を制約変数として定義する
            nj, ni = j + dj, i + di
            if 0 <= nj <= ymax and 0 <= ni <= xmax:
                lit = model.NewBoolVar(f"e{j}_{i}_{nj}_{ni}")
                edge[(j, i, nj, ni)] = lit
                arcs.append((node(j, i), node(nj, ni), lit))

    # マスの4辺のうち、使われる辺の数
    for j, i in product(range(ymax), range(xmax)):
        if board[j][i] != '.':
            model.Add( edge[(j,i,j+1,i)] + edge[(j+1,i,j,i)] + 
                       edge[(j,i,j,i+1)] + edge[(j,i+1,j,i)] + 
                       edge[(j+1,i,j+1,i+1)] + edge[(j+1,i+1,j+1,i)] + 
                       edge[(j,i+1,j+1,i+1)] + edge[(j+1,i+1,j,i+1)]
                       == int(board[j][i]))

    model.AddCircuit(arcs)
    # 空の輪は解ではない: 少なくとも1つの点は通る
    model.AddBoolOr([s.Not() for s in skips])
    return model, edge


def used_edges(solver: cp_model.CpSolver, edge: dict):      # 向きなしの使用辺の集合を返す
    es = set()
    for (j, i, nj, ni), lit in edge.items():
        if solver.Value(lit):
            es.add((j, i, nj, ni) if (j, i) < (nj, ni) else (nj, ni, j, i))
    return es


def solve_board(board: Board, time_limit: float = 60.0):
    model, edge = build_model(board) ### モデルを生成

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    status = solver.Solve(model)

    if status == cp_model.INFEASIBLE: ### 解がなかった
        return None
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE): ### 解が見つかった
        return used_edges(solver, edge)   ### 向きづけを除去した辺の情報を返す
    raise RuntimeError("時間切れ(判定不能)")


def main(path: str) -> None:
    board = read_board(path)
    used_edge = solve_board(board,60.0)

    ymax = len(board)
    xmax = len(board[0])
    print(ymax)
    print(xmax)
    for j in range(ymax) :
        for i in range(xmax) :
             print(board[j][i],end=' ')
        print('')
    for j in range(ymax+1) :
        for i in range(xmax) :
            if ( j , i , j, i+1 ) in used_edge :
                print('1 ',end = '')
            else :
                print('0 ',end = '')
        print('')
    for j in range(ymax) :
        for i in range(xmax+1) :
            if ( j , i , j+1, i ) in used_edge :
                print('1 ',end = '')
            else :
                print('0 ',end = '')
        print('')


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(f"使い方: python {sys.argv[0]} 問題ファイル")
    main(sys.argv[1])

