"""
verify_report.py — 보고서가 지침을 지켰는지 기계로 검사한다.

사람이 눈으로 훑는 대신 코드가 잡아낸다. 보고서를 저장한 뒤 반드시 실행한다.

    python verify_report.py

실패 항목이 있으면 그 문장을 고쳐 다시 저장하고, 통과할 때까지 되풀이한다.
이 스크립트는 skill/ 폴더에서 실행하며, ../report/report.docx 를 검사한다.

검사하는 것
  1. 지침 문장이 보고서에 새어 나왔는지 (가장 자주 생기는 문제)
  2. 한자가 섞였는지 (화합물 -> 化合物 같은 혼입)
  3. 그림이 10장 모두, 1~10 순서로 들어갔는지
  4. 본문 글자 크기가 11pt 인지
  5. 반드시 있어야 할 말이 있는지 / 있으면 안 되는 말이 없는지
  6. skill/ 폴더에 새 파일을 만들지 않았는지
"""

from __future__ import annotations

import re
import sys
import unicodedata
from pathlib import Path

# UTF-8 출력 설정
if sys.stdout.encoding != 'utf-8':
    import io
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

try:
    from docx import Document
except ImportError:
    print("python-docx 가 없습니다. pip install python-docx 후 다시 실행하세요.")
    sys.exit(2)

HERE = Path(__file__).resolve().parent
REPORT = HERE.parent / "report" / "report.docx"

# skill/ 에 원래부터 있어야 하는 것. 이 밖의 파일은 보고서를 쓰며 만든 것이다.
SKILL_ALLOWED = {"SKILL.md", "results_summary.md", "verify_report.py",
                 "README.md", ".gitkeep", "figures", "results"}

# 지침을 그대로 옮겨 적었을 때 나타나는 말투.
# 보고서는 연구를 설명하는 글이지, 작성 규칙을 설명하는 글이 아니다.
LEAK_PATTERNS = [
    (r"되풀이(해|하여)?\s*(서술|기술)하지\s*않는다", "작성 규칙 서술"),
    (r"(표에|같은 표에)\s*섞지\s*않", "작성 규칙 서술"),
    (r"결론을\s*끌어내지\s*않는다", "작성 규칙 서술"),
    (r"넣지\s*않는다", "작성 규칙 서술"),
    (r"(그대로|만)\s*(쓴다|적는다|표기한다|따랐다|따른다)", "작성 규칙 서술"),
    (r"음차(하지|나)", "작성 규칙 서술"),
    (r"변명하듯", "작성 규칙 서술"),
    (r"구조\s*특징\s*절", "내부 자료 이름 노출"),
    (r"값\s*범위\s*절", "내부 자료 이름 노출"),
    (r"results_summary", "내부 자료 이름 노출"),
    (r"한계로\s*반드시", "내부 자료 이름 노출"),
    (r"SKILL\.md", "내부 자료 이름 노출"),
    (r"아래와\s*같이\s*(설명|기술)한다\.", "할 일을 예고하는 문장"),
    (r"(설명|기술|제시)한다\.\s*$", "할 일을 예고하는 문장"),
]

# 결합 양상은 계산하지 않았다. 추측해 쓰면 근거 없는 주장이 된다.
SPECULATION_PATTERNS = [
    r"수소\s*결합을?\s*형성",
    r"소수성\s*상호작용",
    r"것으로\s*보인다",
    r"것으로\s*추정",
    r"기인한\s*것으로",
    r"잔기와\s*(의)?\s*상호작용",
    r"포켓\s*내\s*.{0,10}상호작용",
]

REQUIRED = [
    (r"deucravacitinib", "약물명 deucravacitinib"),
    (r"JH2", "JH2 유사효소 도메인 언급"),
    (r"1\.82", "ChEMBL 후보 선택성 하한 1.82"),
    (r"CHEMBL5774805", "활성 최고 화합물"),
    (r"Breaking of Retrosynthetically", "BRICS 정확한 약어"),
    (r"SAscore", "합성 접근성"),
    (r"13개", "학습셋에 포함된 후보 13개"),
    (r"ZINC|Enamine", "편향 완화 방안"),
    (r"RTX|계산\s*자원|계산자원", "계산 자원 제약"),
    (r"matplotlib", "그림을 matplotlib 으로 그렸다는 서술"),
    # 기준값·개수에는 왜 그 값인지가 함께 적혀야 한다 ("선택한 값의 근거" 표)
    (r"Lipinski|리핀스키", "1차 필터 기준의 근거 (Lipinski 규칙)"),
    (r"Veber|베버", "1차 필터 기준의 근거 (Veber 규칙)"),
    (r"100\s*nM", "pChEMBL 7.0 이 100 nM 이라는 설명"),
    (r"1\s*[μu]M|1\s*마이크로몰", "pIC50 6.0 이 1 μM 이라는 설명"),
    (r"3\.4\s*시간|약\s*3\.4", "도킹 2,500개에 걸린 시간 (계산량 근거)"),
    (r"확률", "hERG·Ames 가 확률값이라는 설명"),
    (r"선택성.{0,20}정렬|정렬하여 상위 20", "최종 20개를 고른 방식"),
]

# 실제로 났던 오타. 표 안의 글자에서도 찾는다.
TYPOS = [
    ("멀태태스크", "멀티태스크"),
    ("멀티테스크", "멀티태스크"),
    ("스캐폴드스플릿", "scaffold split"),
]

FORBIDDEN = [
    (r"데우크라바", "약물명 한글 음차"),
    (r"QSPR", "QSAR 을 QSPR 로 잘못 씀"),
    (r"촉매\s*도메인에\s*TAK", "8S9A 를 촉매 도메인이라고 씀"),
    (r"수소\s*결합\s*수용체와\s*상호작용", "화학적으로 틀린 서술"),
    # 0.395 는 2만 개를 자른 결과이지 선별 기준이 아니다
    (r"0\.395\s*(이상|초과)[^\n]{0,30}(선별|추출|골라)", "0.395 를 선별 기준처럼 씀"),
    (r"유사도[^\n]{0,12}0\.395\s*이상인\s*화합물", "0.395 를 선별 기준처럼 씀"),
]

# 요약의 "데이터 수집" 표는 활성 기록과 고유 화합물을 나눠 싣는다. 둘을 바꿔 쓰면 틀린다.
UNIQUE_COUNTS = ["5,833", "5833", "10,194", "10194", "11,831", "11831", "7,000"]
RECORD_COUNTS = ["16,248", "16248", "19,356", "22,936", "13,711"]

# 읽어서 새로 아는 것이 없는 문장
EMPTY_PATTERNS = [
    r"화합물마다\s*[^\s,]{0,6}\s*값",          # "화합물마다 다양한/상이한/다른 값"
    r"각각\s*다른\s*값을\s*보였",
    r"다양한\s*값을\s*(나타냈|보였|가졌)",
    r"값이\s*(서로\s*)?달랐",
]


def collect_text(doc) -> tuple[str, list[tuple[str, str]]]:
    """본문과 표의 글을 모은다. (전체글, [(출처, 문장)])"""
    units: list[tuple[str, str]] = []
    for p in doc.paragraphs:
        t = p.text.strip()
        if t:
            units.append(("본문", t))
    for tb in doc.tables:
        for row in tb.rows:
            for cell in row.cells:
                t = cell.text.strip()
                if t:
                    units.append(("표", t))
    return "\n".join(u[1] for u in units), units



def units_all_text(units):
    return [t for _, t in units]

def main() -> int:
    if not REPORT.exists():
        print(f"보고서가 없습니다: {REPORT}")
        return 2
    doc = Document(REPORT)
    whole, units = collect_text(doc)
    fails: list[str] = []
    warns: list[str] = []

    # 1. 지침 문장 누출
    for pat, why in LEAK_PATTERNS:
        rx = re.compile(pat)
        for src, t in units:
            if rx.search(t):
                fails.append(f"[지침 누출 / {why}] ({src}) {t[:90]}")

    # 2. 한자 혼입 (한글 보고서에 한자가 섞이면 혼입이다)
    for src, t in units:
        han = sorted({c for c in t if unicodedata.name(c, "").startswith("CJK UNIFIED")})
        if han:
            fails.append(f"[한자 혼입 {''.join(han)}] ({src}) {t[:90]}")

    # 3. 결합 양상 추측
    for pat in SPECULATION_PATTERNS:
        rx = re.compile(pat)
        for src, t in units:
            if rx.search(t):
                fails.append(f"[근거 없는 추측] ({src}) {t[:90]}")

    # 4. 그림
    nums = [int(m.group(1)) for p in doc.paragraphs
            if (m := re.match(r"\s*그림\s*(\d+)\.", p.text))]
    n_img = len([r for r in doc.part.rels.values() if "image" in r.reltype])
    if n_img != 10:
        fails.append(f"[그림] 문서에 삽입된 그림이 {n_img}장이다. 10장이어야 한다.")
    if nums != sorted(nums) or nums != list(range(1, len(nums) + 1)):
        fails.append(f"[그림] 번호가 1~10 순서가 아니다: {nums}")
    if len(nums) != 10:
        fails.append(f"[그림] 그림 설명이 {len(nums)}개다. 10개여야 한다.")

    # 5. 본문 글자 크기
    size = doc.styles["Normal"].font.size
    if size is None or round(size.pt, 1) != 11.0:
        fails.append(f"[글자 크기] 본문이 11pt 가 아니다: {size.pt if size else '지정 없음'}")

    # 6. 필수 / 금지
    for pat, label in REQUIRED:
        if not re.search(pat, whole):
            fails.append(f"[빠짐] {label} 이(가) 보고서에 없다.")
    for pat, label in FORBIDDEN:
        if re.search(pat, whole):
            fails.append(f"[금지] {label}")

    # 6a1. 고유 화합물 수를 '활성 기록' 이라고 부르지 않았는지
    for src, t in units:
        if "활성 기록" not in t:
            continue
        has_unique = any(n in t for n in UNIQUE_COUNTS)
        has_record = any(n in t for n in RECORD_COUNTS)
        if has_unique and not has_record:
            fails.append(
                f"[용어 혼동] 고유 화합물 수를 '활성 기록' 으로 썼다. "
                f"TYK2 는 활성 기록 16,248건 / 고유 화합물 5,833개다. ({src}) {t[:80]}")

    # 6a2. 빈 문장
    for pat in EMPTY_PATTERNS:
        rx = re.compile(pat)
        for src, t in units:
            if rx.search(t):
                fails.append(f"[빈 문장] ({src}) {t[:90]}")

    # 6b. 오타
    for wrong, right in TYPOS:
        for src, t in units:
            if wrong in t:
                fails.append(f"[오타] '{wrong}' -> '{right}' ({src}) {t[:70]}")

    # 6c. 표 요건
    heads = [" ".join(c.text.strip() for c in tb.rows[0].cells) for tb in doc.tables]
    if not any("SAscore" in h for h in heads):
        fails.append("[표 빠짐] 합성 접근성과 도메인 적용성 표가 없다. "
                     "두 계열을 비교하는 표를 6장에 넣는다.")
    if not any("RF RMSE" in h or "Chemprop" in h for h in heads):
        fails.append("[표 빠짐] 모델 성능 비교 표가 없다.")
    for tb, h in zip(doc.tables, heads):
        if re.search(r"\bID\b|chembl_id", h) and "gen_id" not in h:
            if len(tb.rows) > 11:
                fails.append(f"[표 과다] 최종 후보 표가 {len(tb.rows)-1}행이다. "
                             f"상위 10개까지만 넣는다.")
        if "gen_id" in h and len(tb.rows) > 11:
            fails.append(f"[표 과다] 생성 분자 표가 {len(tb.rows)-1}행이다. "
                         f"상위 10개까지만 넣는다.")

    # 7. skill 폴더 오염
    extra = [p.name for p in HERE.iterdir() if p.name not in SKILL_ALLOWED]
    if extra:
        fails.append(f"[skill 오염] 새로 만든 파일이 있다: {', '.join(extra)}  "
                     f"-> ../report/ 로 옮기거나 지운다.")

    # 8. 분량 — 소절이 늘면 여백이 늘어 쪽수가 불어난다. 글자 수로 가늠한다.
    body = [t for s, t in units if s == "본문"]
    n_char = sum(len(t) for t in body
                 if not re.match(r"\s*(그림|표)\s*\d+\.", t)
                 and not re.match(r"\s*\[\d+\]", t)
                 and not re.match(r"\s*8\.?\s*참고문헌", t))
    if n_char > 6500:
        fails.append(f"[분량] 본문이 {n_char:,}자다. 6,500자 이내로 줄인다. "
                     f"(약 12~14장에 해당한다. 설명을 표로 옮기거나 문장을 줄인다.)")

    # 9-1. 제목 / 4장 소절 / 철자 / 없는 범위
    first = body[0] if body else ""
    if re.match(r"\s*1\.?\s*서론", first) or not body:
        fails.append("[제목] 보고서 맨 앞에 제목 줄이 없다. "
                     "SKILL.md 3절의 제목 한 줄을 서론보다 앞에 넣는다.")
    if "선택성 상위 400" not in whole.replace(" ", "") and \
       "선택성상위400" not in whole.replace(" ", ""):
        fails.append("[근거 누락] 생성 분자 400개만 도킹한 이유가 없다. "
                     "'도킹 계산량을 고려해 선택성 상위 400개만 넘겼다' 를 쓴다.")
    cost_sent = []
    for t in body:
        for sent in re.split(r"(?<=다)\.\s*", t):
            if re.search(r"290만|2,897,819", sent) and re.search(
                    r"도킹|GPU|자원|계산량|메모리", sent):
                cost_sent.append(sent.strip()[:40])
    if len(cost_sent) > 1:
        fails.append(f"[중복] 290만 개를 도킹할 수 없다는 말이 {len(cost_sent)}번 나온다. "
                     f"한 번만 쓴다: {' / '.join(cost_sent)}")
    if re.search(r"결과[,，][^.\n]{0,60}결과[,，]", whole):
        fails.append("[중복] 한 문장에 '결과,' 가 두 번 들어갔다. 한 번만 쓴다.")
    if whole.count("1.82~2.38") + whole.count("1.82 ~ 2.38") > 1:
        fails.append("[중복] 최종 후보 선택성 범위를 두 번 썼다. 5장에서 한 번만 쓴다.")
    if re.search(r"250-550|17-40|\d-\d+\s*(Å|개)", whole):
        warns.append("[표기] 수의 범위는 물결표로 통일한다(250~550).")
    tail = [t for t in body if not re.match(r"\s*(그림|표)\s*\d+\.", t)
            and not re.match(r"\s*\[\d+\]", t)
            and not re.match(r"\s*\d\.?\d?\s*(참고문헌|한계와 결론)", t)]
    if tail and len(re.findall(r"다\.", tail[-1])) < 3:
        fails.append("[결론] 결론 마지막 문단이 세 문장보다 짧다. "
                     "재확인·신규 탐색·실험 검증 세 가지를 각각 한 문장으로 쓴다.")

    if "20251259" not in whole or "신혜지" not in whole:
        fails.append("[작성자] 제목 아래 \"덕성여자대학교 AI신약학과 20251259 신혜지\" "
                     "줄이 없다.")
    sub4 = sorted({m.group(1) for t in units_all_text(units)
                   for m in [re.match(r"\s*(4\.\d)", t)] if m})
    if len(sub4) < 6:
        fails.append(f"[소절] 4장 소절 제목이 {len(sub4)}개다. 4.1~4.6 여섯 개를 모두 붙인다.")
    if "Subspaces" in whole:
        fails.append("[철자] BRICS 는 Breaking of Retrosynthetically Interesting "
                     "Chemical Substructures 다. Subspaces 로 쓰지 않는다.")
    for m in re.finditer(r"2,500개[^.\n]{0,20}범위", whole):
        fails.append("[없는 범위] 도킹 후보 2,500개의 범위는 자료에 없다. "
                     "범위는 최종 후보 20개의 값이다.")
        break
    bad_dash = [ch for ch in ("\u2212", "\u2013") if ch in whole]
    if bad_dash:
        warns.append("[기호] 유니코드 빼기표나 en dash 가 섞였다. 보통 하이픈으로 통일한다.")

    # 9. 참고문헌
    ref_items = [t for t in body if re.match(r"\s*\[\d+\]", t)]
    if "참고문헌" not in whole:
        fails.append("[참고문헌] 8장 참고문헌이 없다. SKILL.md 3절 8장의 "
                     "16개 목록을 그대로 옮겨 적는다.")
    elif len(ref_items) != 16:
        fails.append(f"[참고문헌] 항목이 {len(ref_items)}개다. 16개여야 한다. "
                     f"각 항목은 [번호] 로 시작하는 한 문단이다.")
    else:
        nums = [int(re.match(r"\s*\[(\d+)\]", t).group(1)) for t in ref_items]
        if nums != list(range(1, 17)):
            fails.append(f"[참고문헌] 번호가 1~16 순서가 아니다: {nums}")
    REQUIRED_DOI = [
        "10.1093/nar/gkad1004",
        "10.1021/acs.jcim.3c01250",
        "10.1186/s13321-021-00522-2",
        "10.1093/bioinformatics/btae416",
        "10.1002/cmdc.200800178",
        "10.1021/acs.jmedchem.9b00444",
    ]
    miss_doi = [d for d in REQUIRED_DOI if d not in whole]
    if miss_doi:
        fails.append(f"[참고문헌] DOI 가 지침과 다르거나 빠졌다: {', '.join(miss_doi)}  "
                     f"-> 목록을 글자 그대로 옮긴다.")
    if re.search(r"52\(D1\)", whole) and "2023\)" in whole:
        pass
    if "D1180" in whole and "(2023)" in whole.replace(" ", ""):
        warns.append("[참고문헌] ChEMBL 문헌 연도는 2024 다. 2023 으로 적지 않았는지 확인한다.")

    subs = [p.text.strip() for p in doc.paragraphs
            if p.style.name.startswith("Heading")
            and re.match(r"\s*[567]\.\d", p.text.strip())]
    if subs:
        fails.append(f"[소절] 5·6·7장에 소절 제목을 만들지 않는다: {', '.join(subs)}")

    seen = set()
    fails = [f for f in fails if not (f in seen or seen.add(f))]

    print("=" * 60)
    if fails:
        print(f"검사 실패 - 고쳐야 할 항목 {len(fails)}개\n")
        for f in fails:
            print("  x " + f)
        print("\n위 문장을 고쳐 ../report/report.docx 를 다시 저장하고,")
        print("이 스크립트를 다시 실행한다. 통과할 때까지 되풀이한다.")
    else:
        print("검사 통과 - 지침 위반을 찾지 못했다.")
    for w in warns:
        print("  ! " + w)
    print("=" * 60)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
