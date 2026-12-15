"""
structure_features.py
---------------------
SMILES 에서 고리와 작용기를 RDKit 으로 직접 판정한다.

보고서 작성 모델에게 SMILES 문자열만 주면 작용기를 지어낸다.
(실제로 옥솔란을 옥세탄으로, 메틸설포닐을 티오펜으로 잘못 적은 사례가 있었다.)
그래서 구조 특징을 여기서 확정해 글로 적어 넘긴다.

고리는 SMARTS 대신 고리 크기와 원자 구성을 세어 판정한다.
4원·5원·6원 산소 고리를 혼동하지 않기 위해서다.
"""

from __future__ import annotations

from rdkit import Chem

# 작용기는 SMARTS 로 충분히 정확하다
GROUPS: list[tuple[str, str]] = [
    ("설폰아마이드", "S(=O)(=O)N"),
    ("설포닐", "[#6]S(=O)(=O)[#6]"),
    ("카복사마이드", "[#6]C(=O)N"),
    ("우레아", "NC(=O)N"),
    ("에스터", "[#6]C(=O)O[#6]"),
    ("카복실산", "C(=O)[OX2H1]"),
    ("나이트릴", "C#N"),
    ("하이드록시", "[OX2H]"),
    ("1차 아민", "[NX3;H2][#6]"),
    ("2차 아민", "[NX3;H1]([#6])[#6]"),
    ("에터", "[#6][OX2][#6]"),
    ("플루오로", "F"),
    ("클로로", "Cl"),
    ("트라이플루오로메틸", "C(F)(F)F"),
]

ALIPHATIC_O = {3: "옥시란(3원)", 4: "옥세탄(4원)",
               5: "옥솔란(테트라하이드로퓨란, 5원)", 6: "옥산(테트라하이드로피란, 6원)"}
ALIPHATIC_C = {3: "사이클로프로판", 4: "사이클로부탄",
               5: "사이클로펜탄", 6: "사이클로헥산"}
ALIPHATIC_N = {4: "아제티딘", 5: "피롤리딘", 6: "피페리딘"}


def _n_gap(ring: tuple[int, ...], idx: list[int]) -> int:
    """고리 안에서 두 헤테로원자가 몇 칸 떨어져 있는지."""
    a, b = ring.index(idx[0]), ring.index(idx[1])
    d = abs(a - b)
    return min(d, len(ring) - d)


def _aromatic_ring_name(mol, ring) -> str | None:
    atoms = [mol.GetAtomWithIdx(i) for i in ring]
    if not all(a.GetIsAromatic() for a in atoms):
        return None
    sym = [a.GetSymbol() for a in atoms]
    n_idx = [i for i in ring if mol.GetAtomWithIdx(i).GetSymbol() == "N"]
    nN, nO, nS = sym.count("N"), sym.count("O"), sym.count("S")
    size = len(ring)

    if size == 6:
        if nN == 0:
            return "벤젠"
        if nN == 1:
            return "피리딘"
        if nN == 2:
            return {1: "피리다진", 2: "피리미딘", 3: "피라진"}.get(_n_gap(ring, n_idx))
        if nN == 3:
            return "트라이아진"
    if size == 5:
        if nS == 1 and nN == 0:
            return "티오펜"
        if nO == 1 and nN == 0:
            return "퓨란"
        if nS == 1 and nN == 1:
            return "티아졸"
        if nO == 1 and nN == 1:
            return "옥사졸"
        if nN == 1:
            return "피롤"
        if nN == 2:
            return {1: "피라졸", 2: "이미다졸"}.get(_n_gap(ring, n_idx))
        if nN == 3:
            return "트라이아졸"
        if nN == 4:
            return "테트라졸"
    return None


def _aliphatic_ring_name(mol, ring) -> str | None:
    atoms = [mol.GetAtomWithIdx(i) for i in ring]
    if any(a.GetIsAromatic() for a in atoms):
        return None
    sym = [a.GetSymbol() for a in atoms]
    nN, nO, nC = sym.count("N"), sym.count("O"), sym.count("C")
    size = len(ring)
    if nO == 1 and nN == 0 and nC == size - 1:
        return ALIPHATIC_O.get(size, f"산소 포함 {size}원 고리")
    if nO == 0 and nN == 0 and nC == size:
        return ALIPHATIC_C.get(size, f"탄소 {size}원 고리")
    if nN == 1 and nO == 1 and size == 6:
        return "모르폴린"
    if nN == 2 and size == 6:
        return "피페라진"
    if nN == 1 and nO == 0:
        return ALIPHATIC_N.get(size, f"질소 포함 {size}원 고리")
    return None


def describe(smiles: str) -> str | None:
    """한 화합물의 고리·작용기를 사람이 읽을 문장으로."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    ri = mol.GetRingInfo()

    arom, aliph = [], []
    for ring in ri.AtomRings():
        name = _aromatic_ring_name(mol, ring)
        if name:
            arom.append(name)
            continue
        name = _aliphatic_ring_name(mol, ring)
        if name:
            aliph.append(name)

    def uniq(seq):
        seen, res = set(), []
        for x in seq:
            n = seq.count(x)
            key = (x, n)
            if key in seen:
                continue
            seen.add(key)
            res.append(f"{x}×{n}" if n > 1 else x)
        return res

    groups = [name for name, sma in GROUPS
              if (p := Chem.MolFromSmarts(sma)) is not None
              and mol.HasSubstructMatch(p)]

    # 융합 고리계인지 (고리 둘이 원자를 2개 이상 공유)
    fused = False
    rings = ri.AtomRings()
    for i in range(len(rings)):
        for j in range(i + 1, len(rings)):
            if len(set(rings[i]) & set(rings[j])) >= 2:
                fused = True

    parts = []
    if arom:
        parts.append("방향족 고리: " + ", ".join(uniq(arom)))
    if aliph:
        parts.append("지방족 고리: " + ", ".join(uniq(aliph)))
    if fused:
        parts.append("융합 고리계 포함")
    if groups:
        parts.append("작용기: " + ", ".join(groups))
    return " / ".join(parts) if parts else None
