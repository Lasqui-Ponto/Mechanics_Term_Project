# Chameleon Screening and Experimental Observability

## 카멜레온 차폐의 근사 정확도와 관측 가능성

**이동규** | 서울대학교 물리천문학부 | 역학 · 기본물리수학 Term Project

카멜레온 차폐는 주변 환경에 따라 스칼라 장이 매개하는 제5힘이 약해지는
메커니즘입니다. 이 프로젝트는 **그 힘을 계산하는 thin-shell approximation이
얼마나 정확하며, 계산 오차가 실제 실험·관측과의 비교에 어떤 영향을 주는지**
연구합니다. 비선형 장을 직접 계산한 결과를 근사식과 대조하고, 발표된 원자
간섭계 상한과 지구–달 관측의 불확실성을 기준으로 예측 신호를 평가합니다.

1학기 고전역학 프로젝트의 장 분포·시험입자 궤도 시각화에서 출발했습니다.
수치해법과 코드 검증, 물리적 단위, 실제 검출 감도와의 연결에 관한 피드백을
받아, 현재는 **근사 정확도와 관측 가능성을 정량적으로 비교하는 연구**로
확장했습니다. 최신 보고서와 연구 코드는 [`Thin_Shell_Study/`](Thin_Shell_Study/README.md)에 있습니다.

**같은 실험 상한에 도달하는 결합상수는 얼마나 달라질까요?** 구형 챔버에서
thin-shell 근사를 쓰면 약 **7% 더 작은 결합상수**로 같은 상한에 도달합니다.
비선형 해가 상한에 도달할 때 가속도 예측 차이는 당시 측정 불확실성의 약 **0.11배**입니다.
챔버의 모양만 바꾸는 별도 계산에서는 **측정 위치에 따라 힘의 방향**까지 달라졌습니다.

[국문 보고서](Thin_Shell_Study/thin_shell_report_ko.pdf) ·
[English report](Thin_Shell_Study/thin_shell_report.pdf) ·
[계산 코드와 재현 절차](Thin_Shell_Study/README.md#재현-절차) ·
[경계·형상 비교 데이터](Thin_Shell_Study/results/observability/)

## 보고서와 발표자료

| 자료 | 한국어 | English |
|---|---|---|
| 전체 보고서 | [PDF](Thin_Shell_Study/thin_shell_report_ko.pdf) · [TeX](Thin_Shell_Study/thin_shell_report_ko.tex) | [PDF](Thin_Shell_Study/thin_shell_report.pdf) · [TeX](Thin_Shell_Study/thin_shell_report.tex) |
| 발표자료 | [PDF](Thin_Shell_Study/thin_shell_presentation_ko.pdf) · [TeX](Thin_Shell_Study/thin_shell_presentation_ko.tex) | [PDF](Thin_Shell_Study/thin_shell_presentation.pdf) · [TeX](Thin_Shell_Study/thin_shell_presentation.tex) |

이전 단계의 [Term Progress Check](Thin_Shell_Study/Term_Progress_Check/term_progress_check_ko.pdf)와
[소개문](Thin_Shell_Study/Term_Progress_Check/topic_intro_ko.txt)은 진행 당시의 기록으로 보존합니다.
경계의 이동과 챔버 형상을 다룬 새 분석은 전체 보고서 6절에 있습니다.
발표자료는 이전 학기말 발표 시점의 요약입니다.

## 무엇을 알아보는 연구인가요?

Thin-shell approximation은 밀도 높은 물체에서 외부의 힘에 기여하는 부분을
단순화해 계산합니다. 이때 두 단계를 나누어 확인해야 합니다.

1. 물체가 외부에 만드는 힘의 세기인 **effective scalar charge**를 잘 예측하는가?
2. 그 값으로 **실제 관측 위치의 가속도**까지 정확히 예측하는가?

두 예측의 정확도는 서로 다를 수 있습니다. 이 프로젝트는 이 차이를 분리한 뒤,
근사 오차를 백분율뿐 아니라 **실험의 측정 불확실성과 결합상수 경계의 변화**로
평가합니다. 지구–달 사례에서는 물체별 응답 차이를, 궤도 적합 사례에서는 추가
역제곱 힘이 중력 매개변수 `GM`과 구별되는 조건을 살펴봅니다.

이 연구의 기여는 **장 계산 → 근사 오차 → 측정량 → 관측 감도**를
재현 가능한 수치 분석으로 연결하는 데 있습니다.

## 핵심 결과

### 1. Scalar charge의 정확도와 근거리 가속도의 정확도는 다릅니다

고립된 구형 물체의 비선형 경계값 문제(BVP)를 **725개 조건**에서 풀고,
각 조건에서 `1.02R–20R`의 **71개 거리**를 평가했습니다.

- 수치해에서 추출한 asymptotic scalar charge를 사용해도, 원거리 Yukawa 공식을
  `r=1.5R`에 적용하면 가속도 오차가 최대 **16.6%** 에 이릅니다.
- 이 거리에서 725개 중 **100개 조건**은 오차가 10%를 넘습니다.
- `r=5R`, `10R`에서의 최대 오차는 각각 **3.85%**, **1.84%** 입니다.

여기서 `R`은 물체 반지름이며, 거리는 물체 중심에서 잽니다. 이 결과는
원거리에서 정한 계수를 관측 위치에 그대로 적용할 때의 오차를 보여 줍니다.

### 2. 근사 오차를 실제 원자 간섭계의 측정 척도와 비교했습니다

Source·잔류 기체·챔버 벽·외부 공기를 포함한 구대칭 장을 실제 크기와 밀도로
계산했습니다. 기준 실험은 [Hamilton 등의 2015년 원자 간섭계](https://doi.org/10.1126/science.aaa8883)이며,
발표된 단측 95% 가속도 상한 `a95=5.5×10⁻⁶ m/s²`를 사용합니다.

`Λ=2.4 meV, β=1000`에서의 near-source 가속도는 다음과 같습니다.

| 예측 방법 | 가속도 | 역할 |
|---|---:|---|
| Elder 등의 실제 장치 3차원 계산 | `1.200×10⁻⁷ m/s²` | 문헌에서 가져온 장치 예측 |
| 직접 계산한 구대칭 비선형 해 | `1.326×10⁻⁷ m/s²` | 자체 장 계산의 기준값 |
| 구대칭 long-range thin-shell approximation | `1.427×10⁻⁷ m/s²` | 같은 구대칭 조건의 근사 예측 |

두 구대칭 예측의 상대 차이는 **7.61%** 입니다. 같은 `Λ=2.4 meV`에서
비선형 예측이 실험 상한을 지나는 결합상수는 `β≈41468`, thin-shell 예측의
교차점은 `β≈38502`로, 근사식의 경계가 약 **7.15% 낮습니다**.
**비선형 예측의 상한 교차점에서** 두 가속도 예측의 차이는 보고된 측정
불확실성 `u2015=3.7×10⁻⁶ m/s²`의 약 **0.115배**입니다.

![2015년 원자 간섭계 상한과 예측 신호의 비교 및 구대칭 근사 오차](Thin_Shell_Study/figures_physical/laboratory_projection.png)

왼쪽 색은 문헌의 3차원 장치 정규화와 조건부 scaling law를 사용한
`예측 가속도 / 실험 상한`입니다. 곡선은 각 예측이 같은 상한을 지나는
경계입니다. 오른쪽은 두 구대칭 예측의 차이를 측정 불확실성으로 나눈 값입니다.
1092개 매개변수 조합 중 근사 적용 조건을 통과한 **938개**를 비교하며, 이 중
**4개 격자점**에서 두 구대칭 예측의 상한 초과 여부가 달라집니다.
이 개수는 격자를 어디에 놓느냐에 따라 달라집니다. 그래서 `Λ`를 고정한 뒤
가속도가 정확히 상한에 도달하는 `β`를 두 모형에서 각각 찾았습니다.

두 해상도에서 적용 조건을 모두 만족한 **26개 중 21개**의 `Λ` 표본에서,
기본 격자로 계산한 근사식의 경계는 **7.03–7.23%** 낮았습니다. 셀 수를 두 배로
늘리면 경계 이동률은 최대 **0.106%p** 변했습니다. 비선형 해가 상한에 도달할 때
두 가속도의 차이는 측정 불확실성의 **0.113–0.116배**입니다.
[모든 교차점과 적용 조건](Thin_Shell_Study/results/observability/threshold_roots.csv)을 공개합니다.

### 3. 챔버 모양을 바꾸면 힘의 방향도 바뀔까요?

알루미늄 구를 챔버 중심에 두고 반지름을 `61 mm`로 맞춘 뒤, 구형과 높이
`71 mm`인 원통형 챔버의 장을 같은 축대칭 유한요소법으로 풀었습니다.
`Λ=2.4 meV, β=1000`에서 중앙면을 따라 중심에서 멀어지면 장은 어느 지점에서
최대가 됩니다. 그 양쪽에서는 장의 기울기가 반대이므로 제5힘의 방향도 바뀝니다.

| 중심에서 잰 거리와 물리량 | 구형 | 원통형 |
|---|---:|---:|
| 18.3 mm에서 중심 방향의 가속도 | 1.327 × 10⁻⁷ m/s² | 1.253 × 10⁻⁷ m/s² |
| 힘의 방향이 바뀌는 위치 | 29.21 mm | 30.55 mm |
| 30 mm에서의 방향 | 바깥쪽 | 중심 쪽 |

![왼쪽 음영 구간에서 반대로 작용하는 제5힘과 오른쪽 원통 높이에 따른 가속도 변화](Thin_Shell_Study/figures_physical/geometry_comparison.png)

**남은 문제:** 18.3 mm에서 구형의 가속도는 원통형보다 **5.90%** 컸습니다.
[Elder 등(2016), 5.2절](https://arxiv.org/html/1603.06587v1#S5.SS2)의 **18%**와는
차이가 남습니다. 격자를 세분하고 표면 경계값을 바꿔도 차이가 해소되지 않아,
실제 장치의 신호에는 기존 문헌의 3차원 계산값을 유지했습니다.
[형상별 검증표](Thin_Shell_Study/results/observability/geometry_audit.csv) ·
[중앙면의 가속도](Thin_Shell_Study/results/observability/equatorial_profiles.csv)

### 4. 원자·bulk probe·천체가 남기는 신호를 구분했습니다

- **원자와 bulk probe:** 크기·밀도·주변 장에서 screening response `Q_t`를
  추정합니다. 기준 실험 조건에서 원자는 `Q_t=1`로 반응하며, 반지름 `100 μm`,
  밀도 `2200 kg/m³`인 예시 bulk probe는 `Q_t≈0.274`입니다.
- **지구–달:** 제5힘이 추가하는 태양 방향 가속도 차이를 태양의 뉴턴 가속도로
  나눈 `η_EM`을 계산합니다. 균일한 천체와 공통 환경 밀도 `10⁻²¹ kg/m³`를
  가정하면, `Λ=2.4 meV, β=1`에서 `η_EM≈−5.43×10⁻²⁰`입니다.
  이는 [Williams 등의 2012년 LLR 불확실성](https://arxiv.org/abs/1203.2150)
  `1.3×10⁻¹³`의 약 **4.18×10⁻⁷배**입니다.
- **궤도에서의 구별 가능성:** 모든 물체에 같은 비율로 작용하는 정확한 역제곱
  추가 힘은 `GM_fit=GM(1+α)`로 흡수됩니다. 물체별 응답 차이, 거리 의존성,
  독립적인 `GM` 정보가 추가 힘을 구별하는 정보를 제공합니다.

## ‘지도’마다 기준이 다릅니다

| 지도 | 비교하는 양 | 기준의 의미 |
|---|---|---|
| 고립 구의 5th force ratio 지도 | `α=\|a5\|/aN` | 기본값 `α*=0.01`은 수치적 분류를 살피기 위한 선택 |
| 원자 간섭계 감도 지도 | `S95=a_lit/a95` | 발표된 **2015년 실험의 단측 95% 상한**과 비교 |
| 지구–달 관측 감도 지도 | `\|η_EM\|/(1.3×10⁻¹³)` | 발표된 **2012년 LLR 불확실성**과 비교 |

실험실 지도에서 `S95>1`은 해당 예측이 과거 실험 상한을 넘는다는 뜻입니다.
LLR 지도는 예측 신호의 크기를 관측 불확실성과 비교합니다. 회색 영역은
근사 적용 조건을 벗어나 해석을 보류한 곳입니다. 전체 매개변수의 현재 허용
영역을 얻으려면 후속 실험, 장치별 신호 모형, 다른 물리적 제약을 함께 적용해야 합니다.

## 계산과 검증

| 분석 | 방법 | 확인한 내용 |
|---|---|---|
| 실제 단위의 챔버 | 직접 구현한 spherical finite-volume discretization + damped Newton, SciPy banded solver | 단위 변환, 균일 밀도 해, 문헌 벤치마크, 격자 세분화 |
| 실험 상한의 교차점 | Brent 방법으로 결합상수를 바꿀 때마다 장을 다시 계산 | 두 해상도, 교차점의 잔차와 근사 조건 |
| 구형·원통형 챔버 비교 | 축대칭 유한요소법과 중앙면의 장 기울기 | Laplace 방정식의 해석해, 구형 유한체적 해, 3단계 격자 검사 |
| 고립 구 보조 연구 | 두 영역 collocation BVP, SciPy `solve_bvp` | 약한 source의 해석해, 원거리 scalar charge 추출, 영역·허용오차 변화 |
| 초기 1차원 궤도 모형 | adaptive RK45와 직접 구현한 RK4 | 조화진동자 해석해, RK4 수렴 차수, 적분법 간 일치, 에너지 보존 |

새 챔버 해법으로 빈 챔버 계수 `ξ=0.5508`과 구대칭 benchmark 가속도
`5.083×10⁻¹⁰ m/s²`를 얻었습니다. 비교 문헌값은 각각 `0.55`,
`5.0×10⁻¹⁰ m/s²`이며, 가속도 차이는 반올림된 문헌값 대비 **1.67%** 입니다.
13개 기준점에서 격자 수를 두 배로 늘렸을 때 가속도의 최대 변화는 **0.167%** 였습니다.
입력·출처·소스 해시와 실행 환경은 저장된 JSON에 기록합니다.

## 빠른 시작

Python 3.12를 기준으로 검사합니다. 다음은 저장소 루트에서 실행하는
Windows PowerShell 예시입니다.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m unittest discover -v
```

Linux/macOS에서는 `python3 -m venv .venv`로 환경을 만들고, Python 실행 경로를
`.venv/bin/python`으로 바꾸시면 됩니다. PDF 열람에는 계산 환경이 필요하지 않습니다.

저장된 결과로 영·한 보고서와 발표자료 **PDF 4종만 빌드**하려면:

```powershell
.\.venv\Scripts\python.exe scripts/build_study_documents.py
```

`latexmk`, XeLaTeX, Poppler의 `pdfinfo`와 한국어 문서용
`Noto Serif CJK KR`, `Noto Sans CJK KR` 글꼴과 한국어 TeX 패키지가 필요합니다.
결과와 로그는 `output/ci/study-documents/`에 저장됩니다. 이 명령은
기존 연구 결과를 입력으로 사용하며 매개변수 계산을 다시 실행하지 않습니다.

전체 수치 분석을 다시 실행하려는 경우, 목적에 맞는 명령을 선택합니다.

```powershell
# 실제 단위의 실험실·태양계 분석 재계산: 기존 725점 계산과 독립
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_physical_study

# 위 결과를 이용해 실험 상한 교차점과 축대칭 챔버 비교 재계산
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_observability

# 고립 구의 725점 BVP 보조 연구 전체 재계산
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_study --workers 4 --force
```

각 명령은 해당 분석의 저장 결과·그림·문서용 수치 입력을 갱신합니다.
수치 결과를 변경한 뒤에는 PDF도 다시 빌드해야 합니다.
[상세 재현 안내와 CI 검증 범위](Thin_Shell_Study/README.md#재현-절차)를 확인해 주세요.

루트와 하위 폴더의 README만 수정한 경우에도 `main` push와 PR에서
Ubuntu·Windows 수치 테스트와 영·한 PDF 4종 빌드를 실행합니다.
두 CI 작업은 저장된 연구 결과를 사용하며 전체 매개변수 스캔은 재실행하지 않습니다.

## 저장소 구성과 프로젝트의 발전 과정

| 위치 | 내용 |
|---|---|
| [`Thin_Shell_Study/`](Thin_Shell_Study/README.md) | 현재 연구의 코드, 실제 단위 입력, 수치 결과, 영·한 보고서와 발표자료 |
| [`Thin_Shell_Study/results/physical/`](Thin_Shell_Study/results/physical/) | 실험실·태양계 표, 격자 검사, 실행 지표와 자동 생성 TeX 수치 |
| [`Thin_Shell_Study/results/observability/`](Thin_Shell_Study/results/observability/) | 상한 교차점, 챔버 형상·경계조건 검사, 가속도 분포와 보고서 수치 |
| [`Thin_Shell_Study/results/`](Thin_Shell_Study/results/) | 725점 고립 구 연구, 거리별 오차, 수치적 분류 기준의 민감도 |
| [`Thin_Shell_Study/Term_Progress_Check/`](Thin_Shell_Study/Term_Progress_Check/) | 이전 진행 보고 자료 |
| [`term_project_paper.pdf`](term_project_paper.pdf) · [`presentation.pdf`](presentation.pdf) | 1학기 프로젝트 계열의 보고서와 발표자료 |
| [`chameleon_numerics.py`](chameleon_numerics.py) · [`verify_simulation.py`](verify_simulation.py) | 초기 1차원 모형과 해석해·RK4/RK45 검증 |
| [`tests/`](tests/) · [`.github/workflows/`](.github/workflows/) | 수치 단위 테스트와 영·한 PDF 빌드 검증 |

초기 정적 1차원 모형에서 복잡한 궤적만으로 chaos를 주장했던 해석은
수정했습니다. 이 모형은 자율적인 1차원 Hamiltonian 계이며, 현재의 연구
질문은 근사 정확도와 실제 관측량의 구별 가능성에 맞춰져 있습니다.

루트의 1차원 코드에서 `BETA`는 초기 모형의 정규화된 계수입니다.
실제 물리적 결합상수 `β`와 단위·실험 기준의 연결은 `Thin_Shell_Study/`에서
다룹니다. 초기 [`sensor_detectability.py`](sensor_detectability.py)의 개념도와
현재의 물리적 probe response 계산도 이 기준으로 구분합니다.

## 연구 범위와 다음 단계

현재 결과는 `V(φ)=Λ⁵/φ`, universal matter coupling, 정적 구대칭·축대칭 장과 명시한
환경을 대상으로 합니다. 실험실에서는 자체 구대칭 해와 문헌의 3차원 장치
예측을 구분하고, 태양계에서는 공통 환경에서의 leading-order response를 사용합니다.

다음 단계는 구형·원통형 비교에서 문헌과의 차이 규명, 중심에서 벗어난 source와
관통 구멍 및 실제 측정 순서를 포함한 독립적인 3차원 계산,
probe가 장에 미치는 영향의 동시 계산, 대기·태양풍·은하 환경을 연결한 장 계산과
궤도 자료 재적합입니다. 수행한 검증과 후속 과제의 대응은
[`feedback_coverage.json`](Thin_Shell_Study/feedback_coverage.json)에 정리했습니다.

이론 배경과 실험 비교의 주요 문헌은 [연구 폴더의 참고문헌 안내](Thin_Shell_Study/README.md#주요-참고문헌)와
[보고서 참고문헌](Thin_Shell_Study/study_references.tex)에서 확인하실 수 있습니다.
