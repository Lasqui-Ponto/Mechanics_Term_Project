# Chameleon Screening and Experimental Observability

**카멜레온 차폐의 근사 정확도와 관측 가능성**

이동규 · Donggyu Lee | 서울대학교 물리천문학부 | 고전역학 · 기본물리수학 Term Project

[국문 보고서](Thin_Shell_Study/thin_shell_report_ko.pdf) · [English report](Thin_Shell_Study/thin_shell_report.pdf) · [코드와 데이터](Thin_Shell_Study/README.md#코드와-데이터-안내) · [재현 방법](Thin_Shell_Study/README.md#재현-절차)

**제5힘을 계산하는 방법에 따라 같은 실험 결과를 다르게 해석하게 될까요?**

카멜레온 모형에서는 두 물체 사이에 중력 외에도 스칼라 장이 매개하는 **제5힘**이 작용합니다.
이 장과 물질의 결합 세기 β가 같아도 주변 밀도가 높을수록 제5힘의 작용 범위가 짧아집니다.
차폐가 강한 구에서는 표면에 가까운 얇은 층이 외부의 힘에 주로 기여합니다.
이 층의 두께로 힘을 추정하는 방법이 **thin-shell 근사**입니다.

구형 진공 챔버를 모형으로 삼아 2015년 원자 간섭계 실험의 가속도 상한에 해당하는 β를 두 가지 방법으로 구했습니다.
근사식으로 구한 β는 비선형 방정식을 직접 풀어 구한 값보다 **약 7% 작았습니다**.
그렇다면 실험에서 두 예측을 구별할 수 있었을까요? 비선형 해가 상한에 도달하는 β에서
두 가속도의 차이는 **측정 불확실성의 약 0.11배**에 그쳤습니다.

<details>
<summary>Research summary in English</summary>

We compared the thin-shell approximation with a nonlinear solution for a spherical vacuum chamber. The approximation reaches the 2015 atom interferometry acceleration limit at a coupling β about 7% lower than the numerical solution does. At the numerical threshold, the predicted accelerations differ by only 0.113–0.116 times the reported measurement uncertainty.

Chamber shape can also reverse the predicted force. At 30 mm from a centered source, the force points outward in a spherical chamber and inward in a cylinder. At 18.3 mm the spherical prediction is 5.90% larger, compared with 18% in the published calculation. The discrepancy remains unresolved.

</details>

## 가속도 예측과 결합상수 추정

[Hamilton 등의 원자 간섭계 실험(2015)](https://doi.org/10.1126/science.aaa8883)은 알루미늄 구를 원자의
비행 경로 가까이에 놓았을 때와 멀리 옮겼을 때의 위상차를 비교했습니다.
구를 향하는 추가 가속도의 단측 95% 상한은 **5.5 × 10⁻⁶ m/s²**,
보고된 측정 불확실성은 **3.7 × 10⁻⁶ m/s²**입니다.

퍼텐셜 `V(φ) = Λ⁵/φ`에서 에너지 척도 Λ를 2.4 meV로 고정했습니다.
실험과 비교할 때는 실제 장치를 3차원으로 계산한 문헌값을 사용했습니다.
근사식의 영향만 알아보기 위해 같은 구형 챔버에서 비선형 수치해와 근사식을 비교했습니다.

| 계산에 사용한 장치와 방법 | β = 1,000일 때 가속도 | 가속도가 실험 상한에 도달하는 β |
|---|---:|---:|
| 실제 장치 · [Elder 등의 3차원 계산](https://arxiv.org/abs/1603.06587) | 1.2 × 10⁻⁷ m/s² | 45,833 |
| 구형 챔버 · 비선형 수치해 | 1.326 × 10⁻⁷ m/s² | 41,468 |
| 구형 챔버 · thin-shell 근사 | 1.427 × 10⁻⁷ m/s² | 38,502 |

마지막 두 행에서 근사식의 영향을 두 가지 방식으로 읽을 수 있습니다.

- **β를 고정하면** 근사식은 가속도를 **7.61% 크게** 예측합니다(β = 1,000).
- **가속도를 실험 상한에 맞추면** 근사식은 더 작은 β로도 그 값에 도달합니다. β는 41,468에서 38,502로 **7.15% 낮아집니다**.

β가 두 값 사이에 있으면 근사식으로 계산한 가속도만 상한을 넘습니다.
비선형 해가 상한에 도달하는 β ≈ 41,468에서 두 가속도의 차이는 측정 불확실성의 **0.115배**였습니다.

![Λ에 따른 결합상수의 상대 변화와 측정 불확실성 대비 가속도 차이. 원은 영역당 480셀, 십자는 960셀로 계산한 결과입니다.](Thin_Shell_Study/figures_physical/threshold_roots.png)

Λ를 바꿔도 결과는 비슷했습니다. 26개 값 중 두 격자 해상도에서 모두 근사 조건을 만족한 21개를 비교했습니다.
기본 격자에서 근사식으로 구한 β는 **7.03–7.23%** 낮았고(왼쪽), 두 가속도의 차이는
측정 불확실성의 **0.113–0.116배**였습니다(오른쪽).

[상한에 도달하는 β와 검증 결과](Thin_Shell_Study/results/observability/threshold_roots.csv) ·
[원자 간섭계 감도 지도](Thin_Shell_Study/figures_physical/laboratory_projection.png) ·
[계산 코드](Thin_Shell_Study/run_observability.py)

## 챔버의 모양을 바꾸면 힘의 방향도 바뀔까요?

내부 반지름이 61 mm인 두 챔버의 중심에
반지름 9.5 mm인 알루미늄 구를 놓았습니다. 원통의 높이는 71 mm입니다.
Λ = 2.4 meV, β = 1,000에서 축대칭 유한요소법으로 두 챔버의 장을 구하고, 중앙면에서 가속도를 비교했습니다.

![구형과 원통형 챔버의 가속도 비교. 왼쪽 음영 구간에서 두 힘의 방향이 반대이며, 오른쪽은 원통의 높이에 따른 가속도입니다.](Thin_Shell_Study/figures_physical/geometry_comparison.png)

장의 기울기가 0을 지나면 힘의 방향이 뒤집힙니다. 중심에서 그 지점까지의 거리는
구형 챔버에서 **29.21 mm**, 원통형에서 **30.55 mm**입니다. 두 지점 사이인 **30 mm**에서 계산한 제5힘은
구형 챔버에서는 **벽 쪽**으로, 원통형에서는 **중심 쪽**으로 작용합니다.

**선행연구와의 차이.** 중심에서 18.3 mm 떨어진 지점에서는 구형 챔버의 가속도가
원통형보다 **5.90%** 컸습니다. [Elder 등(2016)의 계산](https://arxiv.org/html/1603.06587v1#S5.SS2)에서는
같은 지점에서 **18% 차이**가 났습니다(5.2절, 그림 6). 격자를 세분하고 금속 표면의 장을 바꿔도 차이는 남았습니다.
이 불일치의 원인을 밝히고 실제 장치에서 구의 위치와 관통 구멍을 반영해 3차원으로 장을 계산하는 것이 다음 과제입니다.

[중앙면의 가속도](Thin_Shell_Study/results/observability/equatorial_profiles.csv) ·
[격자와 경계조건 검사](Thin_Shell_Study/results/observability/geometry_audit.csv) ·
[유한요소법 구현](Thin_Shell_Study/axisymmetric.py)

## 어떤 조건에서 제5힘을 구별할 수 있을까요?

- **물체에 가까울 때.** 고립된 구의 비선형 방정식을 725개 조건에서 풀고, 각 해를 71개 거리에서 비교했습니다.
  수치해에서 구한 *scalar charge*를 원거리 공식에 넣어도 구에 가까워지면 오차가 커집니다.
  구의 반지름이 R일 때, 중심에서 1.5R 떨어진 곳의 최대 가속도 오차는 **16.6%**, 5R에서는 **3.85%** 수준이었습니다.
  [거리별 오차 표](Thin_Shell_Study/results/force_distance_summary.csv)
- **센서를 바꿀 때.** 같은 장에서도 센서 자체가 차폐되면 가속도가 줄어듭니다.
  구형 챔버의 중심에서 18.3 mm 떨어진 곳(Λ = 2.4 meV, β = 1,000)에서 반지름 100 μm, 밀도 2,200 kg/m³인
  구형 센서의 가속도는 차폐되지 않은 세슘 원자의 **약 27.4% 수준**입니다. 센서가 주변 장에 미치는 영향은 무시했습니다.
  [센서 크기와 가속도](Thin_Shell_Study/figures_physical/physical_probe_response.png)
- **지구와 달을 비교할 때.** 제5힘이 만드는 태양 방향 가속도 차이를 태양의 중력이 만드는 가속도로 나눴습니다.
  공통 환경 밀도 10⁻²¹ kg/m³, Λ = 2.4 meV, β = 1에서 이 비는 **−5.43 × 10⁻²⁰**으로,
  그 크기는 [2012년 달 레이저 거리 측정(LLR)의 불확실성](https://arxiv.org/abs/1203.2150)의 약 **4.18 × 10⁻⁷배**입니다.
  모든 천체에서 제5힘과 뉴턴 중력의 비가 일정하면 궤도만으로는 태양의 `GM`이 달라진 경우와 구별할 수 없습니다.
  [태양계 감도 지도](Thin_Shell_Study/figures_physical/solar_observability.png) · [궤도 적합 후의 잔차](Thin_Shell_Study/figures_physical/gm_degeneracy.png)

<details>
<summary>세 지도의 색과 기준선 읽기</summary>

| 지도 | 비교하는 양 | 기준의 의미 |
|---|---|---|
| [원자 간섭계](Thin_Shell_Study/figures_physical/laboratory_projection.png) | 왼쪽: 실제 장치의 예측 가속도 / 실험 상한. 오른쪽: 구대칭 예측 간 차이 / 측정 불확실성 | 2015년 실험의 단측 95% 상한과 불확실성 |
| [지구와 달](Thin_Shell_Study/figures_physical/solar_observability.png) | 태양의 중력 가속도로 정규화한 두 천체의 가속도 차이 / LLR 불확실성 | 2012년 관측의 불확실성 1.3 × 10⁻¹³ |
| [고립된 구](Thin_Shell_Study/figures/detectability_map.png) | 5th force ratio α = 제5힘의 크기 / 뉴턴 중력의 크기 | α = 0.01은 근사식에 따라 판정이 바뀌는지 살피기 위해 택한 예시 기준 |

앞의 두 지도는 비율의 상용로그를 색으로 표시합니다. 색상값이 0이면 분자와 분모가 같고,
회색은 근사 적용 조건을 벗어난 곳입니다. 이 비교는 각 실험의 조건과 관측 시점에 한정됩니다.

</details>

## 보고서와 발표자료

| 자료 | 한국어 | English |
|---|---|---|
| 보고서 | [PDF](Thin_Shell_Study/thin_shell_report_ko.pdf) · [TeX](Thin_Shell_Study/thin_shell_report_ko.tex) | [PDF](Thin_Shell_Study/thin_shell_report.pdf) · [TeX](Thin_Shell_Study/thin_shell_report.tex) |
| 발표자료 | [PDF](Thin_Shell_Study/thin_shell_presentation_ko.pdf) · [TeX](Thin_Shell_Study/thin_shell_presentation_ko.tex) | [PDF](Thin_Shell_Study/thin_shell_presentation.pdf) · [TeX](Thin_Shell_Study/thin_shell_presentation.tex) |

**보고서 길잡이** · 6절은 원자 간섭계와 챔버 형상, 7절은 지구와 달의 관측, 8절은 고립된 구의 근사 오차를 다룹니다.
발표자료는 학기말 발표 당시의 요약입니다. 이후 추가한 결합상수와 챔버 형상 비교는 보고서 6.5–6.6절에 있습니다.

## 계산과 검증

[물리 입력과 출처](Thin_Shell_Study/physical_inputs.json) ·
[계산 방법과 전체 데이터](Thin_Shell_Study/README.md) ·
[수치 테스트](https://github.com/Lasqui-Ponto/Mechanics_Term_Project/actions/workflows/numerics.yml) ·
[PDF 빌드](https://github.com/Lasqui-Ponto/Mechanics_Term_Project/actions/workflows/documents.yml)

<details>
<summary>수치해를 어떻게 검증했나요?</summary>

| 계산 | 검증 방법과 결과 |
|---|---|
| [구형 챔버](Thin_Shell_Study/physical_model.py) | 알루미늄 구, 잔류 기체, 강철 벽, 외부 공기의 장을 유한체적법으로 함께 풀었습니다. 별도의 문헌 검증 조건에서 가속도는 5.083 × 10⁻¹⁰ m/s²로 문헌값과 1.67% 차이가 났습니다. [13개 조건](Thin_Shell_Study/results/physical/mesh_audit.csv)에서 셀 수를 두 배로 늘렸을 때 최대 변화는 0.167%였습니다. |
| [실험 상한에 해당하는 β](Thin_Shell_Study/results/observability/metrics.json) | [1,092개 조합](Thin_Shell_Study/results/physical/lab_projection.csv) 중 근사 조건을 통과한 938개에서 두 계산의 상한 초과 여부가 다른 점은 4개였습니다. 이 개수는 격자 배치에 따라 달라지므로 Brent 방법으로 각 β를 다시 구했습니다. 영역당 셀 수를 480개에서 960개로 늘리자 두 β의 상대 차이는 최대 0.106%p 변했습니다. |
| [구형·원통형 챔버](tests/test_observability.py) | 해석해가 알려진 Laplace 방정식으로 축대칭 유한요소법을 검증했습니다. 구형 챔버의 기준점에서 유한요소 해와 유한체적 해의 가속도 차이는 0.0155%였습니다. |
| [고립된 구](Thin_Shell_Study/results/stratified_domain_audit.csv) | SciPy의 `solve_bvp`로 구 안팎의 해를 연결했습니다. 약한 교란의 해석해와 비교하고, 16개 조건에서 계산 영역과 허용오차를 바꿔 결과를 확인했습니다. |

[실험실·태양계 계산 결과](Thin_Shell_Study/results/physical/) ·
[결합상수·챔버 형상 비교](Thin_Shell_Study/results/observability/) ·
[고립된 구의 계산 결과](Thin_Shell_Study/results/) ·
[단위 테스트](tests/)

</details>

<details>
<summary>직접 실행하기 · 단위 테스트, PDF 빌드, 수치 재계산</summary>

저장소 루트에서 Python 3.12로 실행합니다. 다음은 Windows PowerShell 예시입니다.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m unittest discover -v
```

Linux와 macOS에서는 `python3 -m venv .venv`로 환경을 만들고 `.venv/bin/python`을 사용합니다.

```powershell
# 저장된 수치 결과로 영·한 보고서와 발표자료 PDF 4종 빌드
.\.venv\Scripts\python.exe scripts/build_study_documents.py
```

문서 빌드에는 `latexmk`, XeLaTeX, 한국어 TeX 패키지, Poppler의 `pdfinfo`,
Noto Serif CJK KR 및 Noto Sans CJK KR 글꼴이 필요합니다.
PDF와 로그는 `output/ci/study-documents/`에 저장됩니다.

수치 결과를 갱신하려면 아래에서 필요한 계산을 선택하세요. 명령을 실행하면 해당 결과 파일이 바뀝니다.

```powershell
# 실험실과 태양계 분석
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_physical_study

# 위 계산의 저장 결과를 이용한 결합상수·챔버 형상 비교
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_observability

# 고립된 구의 독립 분석: 비선형 경계값 문제 725개 재계산
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_study --workers 4 --force
```

수치 결과를 변경하면 PDF도 다시 빌드합니다. GitHub Actions는 README만 수정해도
Ubuntu·Windows 단위 테스트와 PDF 빌드를 실행합니다. 이때 전체 매개변수 탐색은 반복하지 않습니다.
[상세 재현 절차](Thin_Shell_Study/README.md#재현-절차) · [자동 검증 범위](Thin_Shell_Study/README.md#자동-검증의-범위)

</details>

## 프로젝트의 출발점

1학기 고전역학 프로젝트에서는 장 분포와 시험입자 궤도로 차폐 현상을 시각화했습니다.
수치해법을 검증하고 무차원 계산을 실제 관측 감도와 연결해 달라는 피드백을 받아,
기본물리수학 프로젝트에서는 **근사 오차가 실험의 해석을 얼마나 바꾸는지** 조사했습니다.

초기 1차원 모형의 `BETA`는 정규화된 계수입니다. 위에서 사용한 물리적 결합상수 β는
[현재 연구](Thin_Shell_Study/)에서 정의합니다. 초기의 정적 1차원 모형에서 복잡한 궤적을
혼돈의 증거로 해석했던 부분도 바로잡았습니다.

[1학기 보고서](term_project_paper.pdf) · [발표자료](presentation.pdf) ·
[궤도 계산](chameleon_numerics.py) · [RK4·RK45 검증](verify_simulation.py) ·
[초기 센서 모형](sensor_detectability.py) · [진행 보고](Thin_Shell_Study/Term_Progress_Check/term_progress_check_ko.pdf) ·
[소개문](Thin_Shell_Study/Term_Progress_Check/topic_intro_ko.txt) ·
[피드백 반영 내역](Thin_Shell_Study/feedback_coverage.json) · [참고문헌](Thin_Shell_Study/study_references.tex)
