# Error Cancellation in Chameleon Fifth-Force Predictions

**카멜레온 제5힘 예측에서 근사 오차의 상쇄와 측정 거리에 따른 정확도 역전**

이동규 · Donggyu Lee | 서울대학교 물리천문학부 | 기본물리수학 Term Project

[국문 보고서](Thin_Shell_Study/thin_shell_report_ko.pdf) · [English report](Thin_Shell_Study/thin_shell_report.pdf) · [증명과 구현](Thin_Shell_Study/README.md#정확도-순위가-바뀌는-조건) · [문헌 비교와 임계 거리](Thin_Shell_Study/results/reversal/) · [원래 격자](Thin_Shell_Study/results/crossover/) · [재현 방법](Thin_Shell_Study/README.md#재현-절차)

**멀리서 측정한 장의 세기를 더 잘 맞히는 모형이 물체 가까이에서도 힘을 더 잘 예측할까요?**

카멜레온 모형에서는 스칼라 장이 제5힘을 매개합니다. 차폐가 강하면 구 표면의 얇은 층이 외부의 힘에 주로 기여합니다.
이 연구는 같은 층을 두 가지 방법으로 계산합니다. MS는 층의 부피만 사용하고, AS는 층 안의 위치에 따라 각 부분의 기여를 다르게 가중해 적분합니다.

고립된 구의 **725개 조건 모두**에서 AS가 원거리 장의 세기인 *scalar charge*를 더 정확하게 예측했습니다.
그런데 구 중심에서 반지름의 1.5배 떨어진 곳에서는 **214개 조건에서 MS가 가속도를 더 정확하게 예측했습니다.**

![왼쪽은 실제 힘을 재현하는 계수와 두 모형의 중간값, 오른쪽은 부호를 포함한 가속도 오차입니다.](Thin_Shell_Study/figures/cancellation.png)

밀도비가 10⁵이고 구의 반지름 R이 주변 작용 범위의 0.3배인 예입니다. MS는 장의 세기를 23.04% 크게 잡지만, 원거리 공식을 1.5R에서 쓰면 힘을 16.60% 작게 예측합니다. 두 오차가 곱해져 최종 오차는 **+2.62%** 수준으로 줄어듭니다. AS에서는 같은 방향의 오차가 겹쳐 **−22.83%** 수준으로 커집니다.

| 부호를 포함한 상대오차 | MS · 층의 부피 | AS · 층 내부 적분 |
|---|---:|---:|
| 원거리 scalar charge | +23.04% | −7.48% |
| 1.5R 가속도 | +2.62% | −22.83% |
| 5R 가속도 | +19.69% | −9.99% |
| 10R 가속도 | +22.57% | −7.83% |

## 정확도 순위는 왜 최대 한 번만 바뀔까요?

같은 원거리 공식으로 실제 가속도를 재현하려면 각 거리에서 어떤 계수가 필요할까요?
이 계수 `Q∇(r)`는 균일한 매질 속 고립된 구의 바깥에서 거리가 늘어날수록 감소합니다.
보고서 6절에서는 장 방정식을 미분해 이 성질을 증명했습니다.

두 모형의 가속도 오차가 크기는 같고 부호는 반대인 곳이 임계 거리입니다. 이때 `Q∇`는 두 계수의 중간값과 같습니다.
중간값보다 크면 MS가, 작으면 AS가 더 정확합니다. **힘의 방향이 그대로여도 어느 근사식이 더 정확한지는 달라질 수 있습니다.**

1.02R부터 20R까지 71개 거리에서 두 모형의 절대 상대오차를 직접 비교했습니다. 232개 조건에서 MS에서 AS로 한 번 바뀌었고, 나머지 493개 조건에서는 AS가 계속 더 정확했습니다. 임계 거리는 1.023R–12.299R에 분포했습니다.

### 이 결과는 다른 퍼텐셜과 문헌의 근사식에도 적용될까요?

보고서 6.6–6.9절에서는 두 근사식의 이름 대신 **장 방정식이 만족해야 할 조건**을 찾았습니다.

- 균일한 외부 매질에서 같은 Yukawa 거리 함수를 쓰고, 두 계수는 거리에 따라 변하지 않아야 합니다. 장의 기울기를 Yukawa 기울기로 나눈 값이 줄어들면, 더 큰 계수가 유리하다가 더 작은 계수가 유리해지는 방향으로만 순위가 바뀝니다.
- 선형화한 물질 결합과 역거듭제곱 퍼텐셜 `V ∝ φ⁻ⁿ`에서는 모든 양의 지수에 대해 이 성질이 성립합니다. 지수 0.5, 1, 2, 4를 시험한 **80개 조건 중 42개에서 한 번**, 나머지 38개에서는 한 번도 바뀌지 않았습니다. 두 수치해법의 판정은 모두 일치했습니다.
- [부호 조건이 깨지는 반례](Thin_Shell_Study/figures/two_switches.png)에서는 순위가 두 번 바뀝니다. 유한한 진공 챔버에는 별도의 경계조건이 필요합니다.

**실제 논문의 근사식**도 비교했습니다. [Burrage·Copeland·Hinds의 식 (A.15)–(A.16)](https://arxiv.org/pdf/1408.1409#page=12)과 [Lévy·Bergé·Uzan의 식 (33)–(34)](https://arxiv.org/pdf/2209.07226#page=18)을 같은 표면 기준으로 환산하고, 각 거리의 비선형 가속도와 대조했습니다.

| 1.02R–20R에서 비교한 두 식 | 얇은 층·긴 작용 범위 17곳 | 같은 조건의 추가 중점 12곳 |
|---|---:|---:|
| MS와 AS (프로젝트 기준) | 17곳 역전 | 12곳 역전 |
| LBU와 BCH (논문 외부장) | 17곳 역전 | 12곳 역전 |
| LBU와 BCH의 추가 전개식 (A.19) | 9곳 역전 | 4곳 역전 |
| AS와 PV (층 내부의 위치 가중치만 변경) | 역전 없음 | 역전 없음 |

기준 근사쌍을 문헌의 두 식으로 바꾸자 임계 거리가 중앙값 기준 각각 **18.84%, 20.59% 짧아졌습니다**. 전개 차수를 바꾸면 같은 구간에서 역전 자체가 사라지기도 합니다. 표본은 프로젝트에서 정한 조건으로 선별했습니다. [선정 기준·공식·검증 범위](Thin_Shell_Study/README.md#문헌-근사식과-일반화-검증) · [29개 조건의 부호 있는 오차](Thin_Shell_Study/results/reversal/literature.csv)

![문헌 근사쌍을 사용하면 측정 거리별 오차가 같아지는 지점이 앞당겨집니다.](Thin_Shell_Study/figures/published_pair.png)

## 수치해 없이 예측하는 극한: 작용 범위의 약 55.2%

구의 밀도비 δ가 커지고 반지름과 외부 작용 범위의 비 μ가 작아지는 특정 극한에서, 두 근사쌍의 임계 거리가 **같은 값**으로 수렴합니다.

$$
n=1,\quad \mu\to0,\quad \delta\mu^3\to\infty,\quad \mu\log\delta\to0
\quad\Longrightarrow\quad
\frac{r_\times}{\lambda_C}\to 0.552093\ldots
$$

이 값은 외부 장 방정식으로부터 유도했습니다. δ = μ⁻⁴ 경로의 마지막 점(μ = 10⁻⁴)에서 수치해는 MS–AS 0.54977, LBU–BCH 0.54969를 주었습니다. 반면 μ = 0.03에서는 극한식이 LBU–BCH 거리를 37.7% 길게 예측했습니다. **극한에 얼마나 가까운지**가 이 식의 정확도를 좌우합니다.

![역전 위치의 극한과 이론식의 오차, 격자 세분화에 따른 변화.](Thin_Shell_Study/figures/dense_limit.png)

[극한의 유도](Thin_Shell_Study/reversal_ko.tex) · [극한 경로의 수치표](Thin_Shell_Study/results/reversal/limit.csv) · [고밀도 탐색 구간 확장](Thin_Shell_Study/results/reversal/extended.csv)

## 일반 조건에서 임계 거리를 어떻게 계산할까요?

![임계 거리 지도와 기존 격자 사이의 168개 조건에서 검증한 예측 오차. 회색은 관측 구간에 역전이 없는 조건입니다.](Thin_Shell_Study/figures/crossing_validation.png)

밀도비와 작용 범위만 입력해 장을 독립적으로 풀고, 기울기를 직접 계산한 기준해와 비교했습니다.
아래 거리 오차는 두 방법이 모두 역전을 찾은 경우의 절대 상대오차입니다.

| 검증 집합 | 실제 역전 | 누락 / 오탐 | 거리 오차 중앙값 | 최대 오차 |
|---|---:|---:|---:|---:|
| 기존 격자 725개 | 232 | 0 / 0 | 0.00307% | 0.0381% |
| 추가 중점 168개 | 48 | 0 / 0 | 0.00376% | 0.0265% |

이 결과에는 비선형 장의 독립 계산이 필요합니다. 간단한 2차 전개식은 원거리 장의 세기를 수치해로 알려 줘도 기존 격자의 역전 33개를 놓쳤습니다. 반면 20R에서의 가속도 하나로 외부 적분을 네 번 반복하면 232개를 모두 찾았습니다. 이 입력을 ±0.1% 바꾸면 거리 오차 중앙값은 약 2.7%로 커졌습니다.

[예측 코드](Thin_Shell_Study/crossover.py) · [검증 코드](Thin_Shell_Study/run_crossover.py) · [기존 격자](Thin_Shell_Study/results/crossover/grid.csv) · [추가 검증점](Thin_Shell_Study/results/crossover/off_grid.csv) · [거리별 순위](Thin_Shell_Study/results/crossover/by_distance.csv)

<details>
<summary>Research summary in English</summary>

For an isolated overdense sphere with an inverse-power chameleon potential, we prove that two constant charge estimates with a common Yukawa kernel can exchange their force-accuracy ranking at most once. Error cancellation favours the simpler shell-volume model at short distances in 232 of 725 cases over 1.02–20 source radii. The shell integral gives the better far-field charge in all 725 cases.

An independent radial solution predicted all 48 crossings and 120 non-crossings in a second set of 168 cases. The largest relative distance error was 0.0265%. Inference from one distant force sample is sensitive to its normalization. A chamber wall changes the boundary conditions, so we treat the laboratory geometry separately.

</details>

[한 점 복원의 수렴·민감도 검사](Thin_Shell_Study/results/reversal/anchor.csv)에서 20R의 가속도 입력 오차가 예측 거리에 미치는 영향을 계산했습니다. 원래 232개 교차점의 상대오차 증폭률 중앙값은 27.26배입니다. 반복 계산이 수렴하더라도, 국소 계수 곡선이 완만하면 작은 입력 오차가 큰 거리 오차로 이어집니다.

## 응용: 원자 간섭계의 가속도 상한과 결합상수

[Hamilton 등의 원자 간섭계 실험(2015)](https://doi.org/10.1126/science.aaa8883)은 알루미늄 구를 원자의
비행 경로 가까이에 놓았을 때와 멀리 옮겼을 때의 위상차를 비교했습니다.
구를 향하는 추가 가속도의 단측 95% 상한은 **5.5 × 10⁻⁶ m/s²**,
보고된 측정 불확실성은 **3.7 × 10⁻⁶ m/s²**입니다.

이 절에서는 유한한 챔버 안의 장을 새로 풉니다. 퍼텐셜 `V(φ) = Λ⁵/φ`에서 에너지 척도 Λ를 2.4 meV로 고정했습니다.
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

## 센서와 태양계에서 제5힘을 구별하는 조건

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

**보고서 길잡이** · 6절(5–15쪽)은 오차 상쇄와 임계 거리, 7절은 다른 근사식의 오차, 8절은 원자 간섭계와 챔버 형상, 9절은 지구와 달의 관측을 다룹니다.

**발표자료** · 표지 포함 6쪽으로, 구 가까이에서 두 오차가 상쇄되는 사례부터 정확도 순위가 최대 한 번만 바뀌는 이유, 임계 거리의 수치 예측과 이론적 극한까지 소개합니다.

## 계산과 검증

[물리 입력과 출처](Thin_Shell_Study/physical_inputs.json) ·
[계산 방법과 전체 데이터](Thin_Shell_Study/README.md) ·
[수치 테스트](https://github.com/Lasqui-Ponto/Mechanics_Term_Project/actions/workflows/numerics.yml) ·
[PDF 빌드](https://github.com/Lasqui-Ponto/Mechanics_Term_Project/actions/workflows/documents.yml)

<details>
<summary>수치해를 어떻게 검증했나요?</summary>

| 계산 | 검증 방법과 결과 |
|---|---|
| [단일 역전 정리와 문헌 근사식](tests/test_reversal.py) | 접합식, 외부장 미분, 지수별 해, 반례, 임계 거리 극한, 반복 수렴 조건과 민감도, 저장 통계를 확인합니다. |
| [정확도 역전](tests/test_crossover.py) | 2차 전개식과 직접 적분, 중간값 조건과 가속도 오차, 기존 725개 및 중점 168개의 교차 구간·예측 통계를 대조합니다. |
| [구형 챔버](Thin_Shell_Study/physical_model.py) | 알루미늄 구, 잔류 기체, 강철 벽, 외부 공기의 장을 유한체적법으로 함께 풀었습니다. [문헌과 같은 조건](Thin_Shell_Study/figures_physical/physical_validation.png)에서 영역당 셀 수를 1,920개에서 3,840개로 늘리자 가속도는 0.0058% 변했습니다. 최종값 5.0848 × 10⁻¹⁰ m/s²는 문헌에 표시된 5.0 × 10⁻¹⁰ m/s²보다 1.70% 큽니다. [비교 방법과 해석](Thin_Shell_Study/README.md#문헌-재현과-격자-검사) |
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

문서 빌드에는 `latexmk`, XeLaTeX, `pgfplots`, 한국어 TeX 패키지, Poppler의 `pdfinfo`,
Noto Serif CJK KR 및 Noto Sans CJK KR 글꼴이 필요합니다.
PDF와 로그는 `output/ci/study-documents/`에 저장됩니다.

수치 결과를 갱신하려면 아래에서 필요한 계산을 선택하세요. 명령을 실행하면 해당 결과 파일이 바뀝니다.

```powershell
# 기존 고립 구 격자를 사용해 임계 거리와 검증 자료, 그림 재생성
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_crossover
.\.venv\Scripts\python.exe -m Thin_Shell_Study.crossover_figures
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_reversal
.\.venv\Scripts\python.exe -m Thin_Shell_Study.reversal_figures

# 실험실과 태양계 분석
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_physical_study

# 위 계산의 저장 결과를 이용한 결합상수·챔버 형상 비교
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_observability

# 고립된 구의 독립 분석: 비선형 경계값 문제 725개 재계산
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_study --workers 4 --force
```

고립 구 격자를 변경하면 `run_crossover`부터 `reversal_figures`까지 네 명령을 다시 실행합니다. 수치 결과를 변경하면 PDF도 다시 빌드합니다. GitHub Actions는 README만 수정해도
Ubuntu·Windows 단위 테스트와 PDF 빌드를 실행합니다. 이때 전체 매개변수 탐색은 반복하지 않습니다.
[상세 재현 절차](Thin_Shell_Study/README.md#재현-절차) · [자동 검증 범위](Thin_Shell_Study/README.md#자동-검증의-범위)

</details>

## 프로젝트의 출발점

1학기 고전역학 프로젝트에서는 장 분포와 시험입자 궤도로 차폐 현상을 시각화했습니다.
수치해법을 검증하고 무차원 계산을 실제 관측 감도와 연결해 달라는 피드백을 받아,
기본물리수학 프로젝트에서는 **근사 오차가 실험의 해석을 얼마나 바꾸는지** 조사했습니다. 후속 연구에서는 같은 근사식이 측정 거리에 따라 다른 평가를 받는 이유를 분석했습니다.

초기 1차원 모형의 `BETA`는 정규화된 계수입니다. 위에서 사용한 물리적 결합상수 β는
[현재 연구](Thin_Shell_Study/)에서 정의합니다. 초기의 정적 1차원 모형에서 복잡한 궤적을
혼돈의 증거로 해석했던 부분도 바로잡았습니다.

[1학기 보고서](term_project_paper.pdf) · [발표자료](presentation.pdf) ·
[궤도 계산](chameleon_numerics.py) · [RK4·RK45 검증](verify_simulation.py) ·
[초기 센서 모형](sensor_detectability.py) · [진행 보고](Thin_Shell_Study/Term_Progress_Check/term_progress_check_ko.pdf) ·
[소개문](Thin_Shell_Study/Term_Progress_Check/topic_intro_ko.txt) ·
[피드백 반영 내역](Thin_Shell_Study/feedback_coverage.json) · [참고문헌](Thin_Shell_Study/study_references.tex)
