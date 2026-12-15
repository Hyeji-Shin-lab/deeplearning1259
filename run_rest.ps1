# run_rest.ps1 - 도킹 이후 남은 단계를 한 번에 실행한다.
#   1) 생성 분자 ADMET + Pareto   2) 그림 생성   3) skill 요약
#
# 주의: 자식 프로세스 출력을 Tee-Object 로 파이프하면 ADMET-AI 의 진행률 표시줄이
# cp949 콘솔에서 UnicodeEncodeError 로 죽는다. 그래서 파이프를 쓰지 않고
# Start-Transcript 로 화면 출력을 그대로 기록한다.

$root = "C:\Users\DS\deep-learning1259\tyk2-vs"
$venv = "C:\Users\DS\deep-learning1259\admet_ai\.venv\Scripts\python.exe"
Set-Location $root

$stamp = Get-Date -Format "yyyyMMdd_HHmmss"
$logdir = Join-Path $root "experiment\logs"
if (-not (Test-Path $logdir)) { New-Item -ItemType Directory -Path $logdir | Out-Null }
$log = Join-Path $logdir "run_rest_$stamp.log"

Start-Transcript -Path $log -Force | Out-Null
Write-Host "=== 시작 $(Get-Date -Format 'yyyy-MM-dd HH:mm:ss') ==="

# --- matplotlib 가 있는 파이썬을 고른다 (그림 생성용) ---------------------
$py = "python"
& $py -c "import matplotlib" 2>$null
if ($LASTEXITCODE -ne 0) {
    & $venv -c "import matplotlib" 2>$null
    if ($LASTEXITCODE -eq 0) {
        $py = $venv
        Write-Host "(python 에 matplotlib 이 없어 venv 파이썬을 씁니다)"
    } else {
        Write-Host "(matplotlib 설치 중...)"
        & python -m pip install matplotlib --quiet
    }
}

Write-Host ""
Write-Host "[1/3] 생성 분자 ADMET + Pareto"
& $venv scripts\06_admet_pareto.py --tag _gen `
    --docking experiment\results\stage4_gen_docking_scores.csv `
    --predictions experiment\results\stage6_predictions.csv
if ($LASTEXITCODE -ne 0) { Write-Host "  !! 실패 (code $LASTEXITCODE)" }

Write-Host ""
Write-Host "[2/3] 보고서용 그림 생성"
& $py scripts\09_make_figures.py
if ($LASTEXITCODE -ne 0) { Write-Host "  !! 실패 (code $LASTEXITCODE)" }

Write-Host ""
Write-Host "[3/3] skill 요약 생성"
& $py scripts\10_build_skill_payload.py
if ($LASTEXITCODE -ne 0) { Write-Host "  !! 실패 (code $LASTEXITCODE)" }

Write-Host ""
Write-Host "=== 완료 $(Get-Date -Format 'yyyy-MM-dd HH:mm:ss') ==="
Stop-Transcript | Out-Null
Write-Host "로그 파일: $log"
