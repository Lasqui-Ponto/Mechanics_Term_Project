# 카멜레온 제5힘의 근사 오차와 정확도 역전

[프로젝트 소개](../README.md) · [국문 보고서](thin_shell_report_ko.pdf) · [English report](thin_shell_report.pdf) · [재현 절차](#재현-절차)

## 정확도 순위가 바뀌는 조건

주변보다 밀도가 높은 고립된 구에서, 같은 Yukawa 거리 함수를 사용하는 두 상수 계수를 비교합니다.
MS는 차폐되지 않은 층의 부피를 쓰고 AS는 같은 층의 기여를 위치에 따라 적분합니다. 두 모형은 감쇠 인자도 다릅니다.
반지름에 따른 가중치의 효과만 보려면 아래의 PV와 AS를 비교해야 합니다.

- `Q∇(x)`: 해당 위치에서 수치해의 기울기를 재현하는 국소 계수. `x = r/R`.
- `E_j = |Q_j / Q∇ − 1|`: 모형 j의 가속도에 대한 절대 상대오차.
- `Q_mid = (Q_MS + Q_AS)/2`: 두 오차가 같아지는 중간값. 더 큰 계수인 MS는 `Q∇ > Q_mid`일 때 더 정확합니다.

외부 장 방정식을 미분해 실제 기울기와 Yukawa 기울기의 비가 감소함을 보였습니다.
그래서 `Q∇(a) > Q_mid > Q∇(b)`일 때만 열린 구간 (a,b)에서 역전이 정확히 한 번 일어납니다.
이는 균일한 외부 매질과 무한대의 평형 경계조건을 가정한 결과입니다.
증명과 적분식은 [국문](crossover_ko.tex) · [영문](crossover_en.tex) · [공통 수식](crossover_equations.tex)에 있습니다(보고서 6절).

![국소 계수와 오차의 상쇄](figures/cancellation.png)

## 문헌 근사식과 일반화 검증

[수식과 증명(국문)](reversal_ko.tex) · [English](reversal_en.tex) · [공통 수식](reversal_equations.tex) · [계산 모듈](reversal.py) · [집계](run_reversal.py) · [그림](reversal_figures.py) · [자동 검증](../tests/test_reversal.py) · [전체 지표](results/reversal/metrics.json)

### 1. 정리: 최대 한 번과 정확히 한 번의 차이

외부 방정식을 `u'' + 2u'/x = f(u)`, `f(1)=0`, `f'(1)=μ²>0`으로 놓습니다. 양의 외부 해가 1보다 작고 증가하며, 무한대에서 가중 Wronskian이 0이 되는 경우입니다. `p=u'`, `h=(1+μx)exp[−μ(x−1)]/x²`, `Q∇=p/(s h)`로 쓰면

$$
Q_\nabla'(x)=-\frac{1}{s x^2 h(x)^2}
\int_x^\infty t^2 h(t)p(t)\,[f'(u(t))-\mu^2]\,dt .
$$

- 외부에서 `f'(u)>μ²`이면 더 큰 계수가 유리하다가 작은 계수가 유리해지는 방향으로만 바뀝니다. `f'(u)<μ²`이면 반대 방향입니다. 실제 역전에는 두 끝점이 중간값 양쪽에 있어야 합니다. 같은 계수는 항상 동률입니다.
- `V ∝ φ⁻ⁿ`, 선형화한 물질 결합에서는 `f'(u)=μ² u⁻⁽ⁿ⁺²⁾`이므로 **모든 n>0**에 성립합니다. 지수형 물질 결합을 유지해도 `D² ≤ (n+1)(n+2)`이면 충분합니다. 여기서 D는 φ∞/M_c입니다. 이 부등식을 벗어나면 가중 적분을 다시 평가해야 합니다.
- [두 번 역전되는 구성 예](figures/two_switches.png)는 양의 유효질량과 Yukawa 꼬리만으로는 결론을 보장하지 못하는 이유를 보여 줍니다. 서로 다른 작용 범위, 거리 의존 센서 반응, 유한 챔버는 별도로 검토해야 합니다.
- [지수별 검증 80건](results/reversal/powers.csv): n=0.5, 1, 2, 4에 대해 각각 11, 13, 9, 9건 역전. 두 영역 collocation으로 구한 직접 기울기와 독립 유한요소 해의 외부 적분을 비교했습니다. 301개 반지름에서 24,000개 인접 구간의 증가·역방향 전환은 0건입니다. 지수를 바꾼 계산은 D=0이며 두 계수는 동일한 MS·AS 처방으로 정했습니다.

### 2. 문헌의 원식, 정규화와 대조군

모두 n=1에서 같은 δ, μ를 입력하고 `u=1−sQ exp[−μ(x−1)]/x`로 환산합니다. `s=μ²δ/6`, `u_c=δ⁻¹ᐟ²`, `ε=(1−u_c)/(3s)`입니다. 완전한 외부장 식을 미분하므로 거리 인자 `1+μx`를 유지합니다.

| 표기 | 출처와 구현 |
|---|---|
| BCH | [Burrage, Copeland & Hinds, (A.15)–(A.16)](https://arxiv.org/pdf/1408.1409#page=12). `t_B² = 1−2ε/(1−u_c)`, `Q_B=exp(−μ)(1−t_B³)`. 논문의 중심 기준 감쇠를 표면 기준으로 바꿉니다. |
| BCH₁ | 같은 논문의 (A.19)에서 부피를 한 차례 더 근사한 `Q_B1=exp(−μ)/s`. μx까지 작아야 하는 (A.21)과 구별합니다. |
| LBU | [Lévy, Bergé & Uzan, (33)–(34) 및 바로 아래 삼차식](https://arxiv.org/pdf/2209.07226#page=18). `−μt³/[3(1+μ)] + t²/2 + ε − [1/(1+μ)+1/2]/3 = 0`에서 [0,1] 안의 근을 사용합니다. 근이 없으면 t=0입니다. `Q_L=(1−t³)/(1+μ)`. |
| MS·AS·PV·LR | 프로젝트의 비교 기준입니다. MS와 PV는 감쇠 계수만, PV와 AS는 층 내부의 위치 가중치만 다릅니다. CSV의 `kw`는 보고서의 LR입니다. |

[문헌 비교표](results/reversal/literature.csv)는 원래 격자와 24×28개 로그 중점에 프로젝트의 기존 조건 **ε<0.1, m_cR>10, μ<0.035**를 적용한 17+12건입니다. 두 문헌에서 합의한 유효 범위나 실험적 제약을 뜻하지 않습니다. 두 표본에서 모두 `u_c<0.0065`, `μ<0.032`입니다. 별도 연구에서 장치 전체에 대해 얻은 수치를 재현하는 대신, 같은 고립 구에 두 논문의 외부장 공식을 적용했습니다.

- `*_near_pct`, `*_far_pct`: 1.5R, 20R에서 부호가 있는 상대오차(%). `*_x`: 두 절대 상대오차가 같아지는 r/R. 빈칸은 해당 열린 구간에 역전이 없다는 뜻입니다.
- `lbu_bch_x`는 허용오차 2×10⁻⁷, 외부 경계 16/μ의 직접 기울기입니다. `base_x`는 2×10⁻⁶, 10/μ입니다. 두 계산의 차이는 최대 0.00016%, 독립 유한요소 해와 정밀 기준해의 차이는 최대 0.00189%입니다.
- [기존 725개 조건의 대조군](results/reversal/controls.csv)은 저장된 71개 거리의 표본 비교입니다. MS–AS와 MS–PV의 역전 조건은 232곳으로 일치합니다. AS–PV는 전체 62곳에서 역전하지만 위의 두 선별 표본에서는 0곳입니다.
- [밀도비를 확장한 12건](results/reversal/extended.csv)에서는 LBU–BCH가 20R 안에서 4번, 작용 범위의 6배 안에서 12번 역전합니다. `*_long_x`와 `long_x`가 확장된 구간의 결과입니다.

### 3. 수치해를 쓰지 않는 극한식과 한 점 복원의 민감도

**극한식.** n=1, D=0에서 `μ→0, δμ³→∞, μ log δ→0`으로 보내면 두 근사쌍 모두 `sQ_mid=1−μ/2+o(μ)`입니다. 표면 근처의 비선형 항을 따로 제어하면 원거리 진폭은 `A=1−(3/4)μ log 3+o(μ)`입니다. 따라서 `z=m∞ r`에 대한 다음 식의 유일한 양의 근이 임계 거리의 극한입니다.

$$
E_1(z)+\frac{z-1}{1+z}e^{2z}E_1(3z)=\log 3-\frac{2}{3},\qquad z_*=0.552092868\ldots
$$

[δ=μ⁻⁴ 경로 8건](results/reversal/limit.csv)에서 `*_fine_z`와 `*_coarse_z`는 영역당 각각 131,072개와 65,536개 구간을 쓴 값입니다. `*_prediction_pct`는 100(z*/z_fine−1), `*_mesh_pct`는 100|z_coarse/z_fine−1|입니다. 얇은 층의 부피 차를 안정적으로 계산하려고 1−t를 미지수로 쓰고 AS는 8점 Gauss–Legendre 적분으로 구했습니다. 별도 collocation으로 확인한 네 점에만 `*_reference_z`를 기록했습니다. 작은 μ 네 점의 빈칸은 검증용 해가 없다는 뜻입니다.

**한 점 복원.** [893건의 수축 조건과 민감도](results/reversal/anchor.csv)는 앞선 n=1 격자와 추가 검증점의 20R 가속도만 입력으로 사용합니다. 4회 반복한 결과를 직접 미분해 상대 조건수 κ를 구하고 ±10⁻⁷의 상대 변화로 검산했습니다. `contraction`은 1.02R부터 계산한 수축률의 상한입니다. 충분조건을 만족하는 범위를 찾은 경우는 655/725, 157/168건입니다. 빈칸은 수렴을 판정하지 못한 경우입니다. 시작점을 2R로 바꾸면 전부 통과하지만 더 가까운 교차점을 놓칠 수 있습니다. `bound_h`는 유한 사다리꼴 격자에서 진폭 H의 반복 오차 상한입니다. 실제 임계 거리나 측정 불확실성의 상한으로 해석할 수 없습니다.

[그림: 문헌 식으로 바꾼 결과](figures/published_pair.png) · [그림: 극한과 격자 오차](figures/dense_limit.png) · [보고서에 삽입한 수치](results/reversal/numbers.tex)

## 임계 거리 검증 자료

[기존 격자](results/crossover/grid.csv) · [새 검증점](results/crossover/off_grid.csv) · [거리별 집계](results/crossover/by_distance.csv) · [통계](results/crossover/metrics.json)

기존 25×29 격자의 71개 거리에서 두 가속도 오차의 차이를 직접 비교했습니다.
1.02R–20R 사이에서 232개는 MS에서 AS로 한 번 바뀌고 493개는 AS가 계속 우세했습니다.
기존 자료에서 `Q∇`가 소폭 증가한 3,129쌍(최대 상대 증가 8.09×10⁻⁷)은 보정하지 않았습니다.
역전 구간은 정밀한 collocation 해에서 두 절대오차의 차이를 Brent 방법으로 다시 풀어 확인했습니다.
기존의 음성 사례는 저장된 기울기를 사용하고 독립 계산과 불일치하면 다시 풉니다.
추가 12×14개는 양 축에서 번갈아 고른 로그 구간의 중점이며, 모두 새로 풀었습니다.

| CSV 열 | 의미와 필요한 입력 |
|---|---|
| `reference_x` | 기준 거리 r/R. `solve_bvp` 허용오차 2×10⁻⁶, 520개 초기 절점, 외부 경계 max(100, min(1000, 10/μ)). 거리 열의 빈칸은 조사 구간 안에 교차점이 없다는 뜻입니다. |
| `quadratic_as_x`, `quadratic_far_x` | 외부 장 2차 전개. 각각 AS와 수치해의 원거리 계수를 사용합니다. 기존 232개 중 55개, 33개를 놓칩니다. |
| `radial_x`, `coarse_x` | δ, μ만 필요한 독립 유한요소 계산. 영역당 1024개와 512개 구간. 장을 적분해 복원한 계수와 중간값이 만나는 거리입니다. |
| `anchored_x`, `one_step_x`, `eight_step_x` | 20R에서의 5th force ratio 한 점을 추가로 사용한 외부 적분. 각각 4, 1, 8회 반복합니다. 독립 예측과 구분합니다. |
| `minus_x`, `plus_x` | 20R의 입력만 −0.1%, +0.1% 바꾼 4회 반복 결과입니다. 실제 장치의 오차 분포를 가정하지 않습니다. |

기존 격자와 추가 검증점에서 독립 계산은 각각 232/232개, 48/48개의 역전을 찾았고 오탐은 없었습니다.
기준 거리 대비 최대 상대 차이는 각각 0.0381%, 0.0265%입니다. 예측이 존재할 때만 거리 오차를 계산하므로
누락과 오탐도 확인해야 합니다. 집계 열 `tp, fn, fp, tn`은 적중, 누락, 오탐, 역전 없음의 올바른 예측을 뜻합니다.

![임계 거리와 추가 검증점의 상대오차](figures/crossing_validation.png)

## 실험과의 연결

원자 간섭계에서는 상한에 해당하는 결합상수의 변화를 측정 불확실성과 비교합니다.
벽이 있는 챔버에서는 장의 기울기 자체가 부호를 바꿀 수 있습니다.
태양계에서는 지구와 달의 상대 가속도를 관측 불확실성에 비추어 평가합니다.

## 보고서와 발표자료

| 자료 | 한국어 | English |
|---|---|---|
| 전체 보고서 | [PDF](thin_shell_report_ko.pdf) · [TeX](thin_shell_report_ko.tex) | [PDF](thin_shell_report.pdf) · [TeX](thin_shell_report.tex) |
| 오차 상쇄·단일 역전·임계 거리 예측 발표자료 · 표지 포함 6쪽 | [PDF](thin_shell_presentation_ko.pdf) · [TeX](thin_shell_presentation_ko.tex) | [PDF](thin_shell_presentation.pdf) · [TeX](thin_shell_presentation.tex) |

[Term Progress Check PDF](Term_Progress_Check/term_progress_check_ko.pdf) ·
[TeX](Term_Progress_Check/main.tex) ·
[첫 쪽 소개문](Term_Progress_Check/topic_intro_ko.txt) ·
[빌드 안내](Term_Progress_Check/BUILD.txt)는 이전 진행 단계의 기록입니다.

## 물리 모형과 단위

자연단위계 `ℏ=c=1`, reduced Planck mass $M_{\rm Pl}=(8\pi G)^{-1/2}$에서

$$
V(\phi)=\frac{\Lambda^5}{\phi},\qquad
A(\phi)=e^{\phi/M_c},\qquad M_c=\frac{M_{\rm Pl}}{\beta}.
$$

실제 단위의 계산은 `φ/M_c≪1`에서 matter coupling을 선형화하고,

$$
\nabla^2\phi=-\frac{\Lambda^5}{\phi^2}+\frac{\rho}{M_c},
\qquad
a_5=-\frac{c^2 Q_t}{M_c}\frac{d\phi}{dr}
$$

를 사용합니다. 마지막 식에서는 `φ`, `M_c`를 eV, `r`을 m로 두어
`a5`를 m/s²로 얻습니다. SI 밀도와 자연단위 밀도의 변환, `ℏc`, `M_Pl`은
[`physical_model.py`](physical_model.py)에 구현되어 있습니다.
`λ_C=ℏc/m_eff`가 SI 작용 범위입니다.

물체가 외부에 만드는 장의 세기를 effective scalar charge로, 작은 probe의
screening response를 `Q_t`로 나타냅니다. `Q_t=1`이면 장에 완전히 반응하고,
`Q_t<1`이면 차폐로 가속도가 줄어듭니다. 무차원 고립 구의 변수는
`δ=ρ_c/ρ_∞`, `μ=m_∞R`이며, 실제 단위 분석과 별도의 입력 공간입니다.

## 실제 단위의 원자 간섭계 분석

### 장치 입력과 수치해법

입력값·출처·계산상 선택은 [`physical_inputs.json`](physical_inputs.json)에 기록합니다.
기준 조건은 Elder 등의 장치 모형을 구대칭으로 단순화한 것입니다.

| 항목 | 채택한 값 |
|---|---|
| 알루미늄 source 반지름 / 밀도 | `9.5 mm` / `2700 kg/m³` |
| 챔버 내부 반지름 | `61 mm` |
| 강철 벽 두께 / 밀도 | `20 mm` / `7000 kg/m³` |
| 잔류 기체 밀도 | `6.6×10⁻¹⁴ kg/m³` |
| 외부 공기 밀도 / 계산 영역 두께 | `1 kg/m³` / `20 mm` |
| Source 표면부터 원자까지의 유효 거리 | `8.8 mm` |

직접 구현한 **conservative spherical finite-volume discretization과 damped
Newton iteration**으로 source·기체·벽·공기의 장을 함께 계산합니다.
물질 경계를 격자 면에 맞추고, 짧은 작용 범위에 대응하도록 경계 부근을
세분합니다. 중심에서는 flux가 0이며, 바깥 경계에는 공기의 equilibrium field를
사용합니다. Newton 반복의 tridiagonal linear system은 SciPy `solve_banded`로 풉니다.
장 값은 양수로 유지하며, shell structure와 가속도는 계산한 해에서 얻습니다.

### 문헌 재현과 격자 검사

| 검증 | 자체 계산 | 비교 기준 |
|---|---:|---:|
| 빈 챔버 중심장의 계수 `ξ` | `0.5508` | Elder 등의 `0.55` |
| 구형 챔버의 가속도 (영역당 960 → 3,840셀) | `5.083 → 5.0848` | Elder 등의 `5.0` (단위: `10⁻¹⁰ m/s²`) |
| 13개 기준점의 격자 수 두 배 검사 | 가속도 최대 변화 `0.167%` | 기본값: 영역당 480개 셀 |

[Elder 등(2016) §5.1의 사례 3](https://arxiv.org/abs/1603.06587)과 같은 조건에서 비교했습니다.
`Λ=0.1 meV, β=1000`이고, 반지름 50 mm의 챔버 중앙에 반지름 10 mm의 구를 놓고 표면에서 8.8 mm 떨어진 지점의 가속도를 구했습니다.
[그림 12(a)](figures_physical/physical_validation.png)에서 [영역당 셀 수](results/physical/benchmark_refinement.csv)를
1,920개에서 3,840개로 늘렸을 때 가속도는 **0.0058%** 변했지만, 문헌에 표시된 계산값과의 차이는 **1.70%**였습니다.

[곡면을 따라 배치한 유한요소 격자](results/physical/benchmark_meridian.csv)에서는 가속도가 같은 단위로 5.0839였습니다.
[3차원 직교격자](results/physical/benchmark_cartesian.csv)에서는 간격을 0.50 mm에서 0.25 mm로 줄이자
4.954에서 5.025로 바뀌었습니다. 둘 다 유효숫자 두 자리로는 5.0입니다.
곡면과 기울기를 계산하는 방식에 따라 이 정도 차이가 생길 수 있습니다. 원 논문은 이 사례의 격자 간격과 기울기 보간법을 명시하지 않았습니다.
그림 12(b)의 [13개 조건](results/physical/mesh_audit.csv)은 표 4의 장치에서 격자에 따른 변화를 별도로 확인한 결과입니다.

### 실험 상한과 가속도 예측의 비교

[Hamilton 등(2015)](https://doi.org/10.1126/science.aaa8883)이 발표한 단측 95%
인력 가속도 상한 `a95=5.5×10⁻⁶ m/s²`와 총 측정 불확실성
`u2015=3.7×10⁻⁶ m/s²`를 서로 다른 목적으로 사용합니다.

- `a95`: 예측 가속도가 해당 실험의 상한을 넘는지 비교하는 기준.
- `u2015`: 두 계산 방법의 가속도 차이가 측정 불확실성에 비해 얼마나 큰지
  나타내는 척도.

실제 간섭계는 source의 near/far 배치를 바꾸어 가속도가 만드는 위상차를
측정합니다. Far 배치에서는 source가 옆으로 이동합니다. 실험과의 비교에는
[Elder 등(2016)](https://arxiv.org/abs/1603.06587)의 실제 3차원 장치 예측을 사용합니다.

$$
a_{\rm lit}(\Lambda,\beta)=1.2\times10^{-10}\beta
\left(\frac{\Lambda}{2.4\ {\rm meV}}\right)^{5/3}
\mathrm{m\,s^{-2}},\qquad S_{95}=\frac{a_{\rm lit}}{a_{95}}.
$$

`1.2×10⁻¹⁰`은 문헌의 3차원 장치 정규화입니다. `Λ^(5/3)` 확장은
충분히 차폐된 source와 벽, 작은 기체 밀도항, unscreened atom이라는 조건을
진단한 영역에서 사용합니다. 자체 구대칭 장은 source가 챔버 중심에 있는
별도의 비교 모형이며, 두 반지름에서 가속도를 빼는 방식으로 실제 near/far
측정 순서를 대체하지 않습니다.

`Λ=2.4 meV`에서의 결과:

| 예측 | `β=1000`의 가속도 | `a=a95`인 `β` |
|---|---:|---:|
| 문헌의 3차원 장치 정규화 | `1.200×10⁻⁷ m/s²` | `45833` |
| 자체 구대칭 비선형 해 | `1.326×10⁻⁷ m/s²` | `41468` |
| 구대칭 long-range thin-shell approximation | `1.427×10⁻⁷ m/s²` | `38502` |

- `β=1000`에서 두 구대칭 가속도의 상대 차이는 비선형 해 기준 **7.61%**입니다.
- 비선형 예측의 **상한 교차점 `β≈41468`에서** 두 예측의 차이는 `u2015`의
  **0.115배**입니다.
- 같은 `Λ`에서 두 결합상수 경계의 상대 이동은
  `(β_thin−β_num)/β_num≈−7.15%`입니다.
- 실험실 격자는 **1092개 조건**이며, 근사 적용 진단을 통과한 **938개** 중
  **4개**에서 두 구대칭 예측의 실험 상한 초과 여부가 달라집니다.
- 통과 영역에서 구대칭 기준점의 진폭과 `Λ^(5/3)β` scaling을 이용한 예측은
  구대칭 수치해와 최대 **0.79%** 차이가 납니다.

![실험 상한과의 비교 및 측정 불확실성 대비 근사 오차](figures_physical/laboratory_projection.png)

왼쪽 색은 `S95`, 검은 선은 `S95=1`입니다. 금색·보라색 선은 두 구대칭
예측에 같은 상한을 적용한 경계입니다. 오른쪽 색은
`|a_thin−a_sphere|/u2015`입니다. 두 패널은 **예측 방법의 차이**와
**실험의 측정 척도**를 함께 보여 줍니다.

### 근사 적용 진단과 지도 해석

실험실 지도에서 해석하는 점은 다음 조건을 모두 통과합니다.

- Source와 벽의 equilibrium field가 각각 빈 챔버 중심장의 1% 미만.
- 기체 밀도항/퍼텐셜항의 비가 1% 미만.
- 원자 response의 상한 적용 전 값이 10 초과.
- `max(φ)/M_c<10⁻³`.

이 값들은 scaling law의 적용 영역을 고르는 **근사 진단**입니다. 검출·제약
비교의 기준은 발표된 `a95`입니다. 회색은 진단을 통과하지 못해 비교에서 제외한
영역입니다. `S95<1`은 이 과거 실험의 상한 아래에 있다는 뜻이며, 후속 실험과
다른 물리적 제약까지 반영한 현재의 전역 허용 영역을 구하려면 별도 결합 분석이 필요합니다.

### 같은 실험 상한에 해당하는 결합상수의 이동

`4/938`은 지정한 격자점에서 두 판정이 달랐던 횟수입니다. 격자 위치에 덜 민감한
비교를 위해 고정된 `Λ`마다 `a_num(β_num)=a95`, `a_thin(β_thin)=a95`를 풉니다.
저장된 가속도 표에서 상한을 사이에 둔 구간을 찾고, Brent 방법의 각 단계에서
장을 다시 계산합니다. 근을 찾는 상대 허용오차는 `10⁻⁹`이며, 모든 교차점에서
`|a/a95−1|`은 `2.2×10⁻¹⁰` 미만이었습니다. 이 잔차는 근을 찾은 정밀도입니다.
장 계산의 이산화 오차는 공간 격자를 별도로 세분해 검사합니다.

| 지표 | 무엇을 측정하나요? | 기본 격자 결과 |
|---|---|---:|
| `100(β_thin/β_num−1)` | 상한에 해당하는 결합상수의 상대 이동 | −7.23% ~ −7.03% |
| `B95 = abs(a_thin(β_num)−a95)/u2015` | 비선형 해가 상한에 도달할 때 두 예측의 차이 | 0.113 ~ 0.116 |

두 교차점 모두 영역당 480셀과 960셀에서 근사 조건을 통과한 경우는 26개 중
**21개**입니다(`Λ=0.261–10 meV` 범위의 이산 표본). 세분화에 따른 이동률 변화는
최대 **0.106%p**입니다. `Λ=2.4 meV`에서는 −7.15%에서 −7.09%로 변했습니다.
따라서 약 7% 낮아지는 경향이 핵심이며, 표본 사이의 미세한 변화는 수치 해상도에도
민감합니다. 제외한 5개 조건의 교차점과 진단 결과도 CSV에 남겨 두었습니다.

![두 공간 격자에서 다시 계산한 결합상수 경계 이동률과 측정 불확실성 대비 편차](figures_physical/threshold_roots.png)

### 챔버 형상과 힘의 방향

`Λ=2.4 meV, β=1000`에서 균일한 알루미늄 구(반지름 9.5 mm)를 중심에 놓고
내부 반지름 61 mm의 구형과 원통형(높이 71 mm) 챔버를 비교합니다.
기체 영역에서 축대칭 장을 계산하고 두 금속 표면의 장을 각 물질의 평형값으로
고정합니다. 축과 중앙면에는 대칭조건을 둡니다. 원통 좌표의 부피 가중치 `s`를
포함한 쌍선형 사각형 요소, 2×2 Gauss 적분과 비선형 항의 절점 가중치를 사용합니다.
중앙면의 장을 cubic spline으로 보간해 미분한 뒤 중심 쪽을 양수로 표시합니다.

![중앙면의 가속도 영점과 원통 높이에 따른 기준점 가속도 변화](figures_physical/geometry_comparison.png)

| 검사 | 결과 |
|---|---|
| 해석해 `z²−s²/2`를 갖는 Laplace 문제 | 반지름 방향 16→64 요소에서 부피 가중 RMS 오차 3.77×10⁻³→2.45×10⁻⁴ |
| 64×32, 128×64, 256×128 격자 | 뒤의 두 격자에서 기준점 가속도 변화 최대 0.055% |
| 구형 해법 교차 검증 | 기체만 푼 유한요소 해와 영역당 960셀로 네 영역을 푼 유한체적 해의 기준점 차이 0.0155% |
| 두 표면 장을 모두 2배로 변경 | 중간 격자에서 `100(a_sph/a_cyl−1)` 변화 0.00025%p |

가속도가 0이 되는 반지름은 구형 **29.21 mm**, 원통형 **30.55 mm**입니다.
두 영점 사이인 30 mm에서는 각각 **−5.09×10⁻⁹**, **+3.00×10⁻⁹ m/s²**로
힘의 방향이 다릅니다. 0 부근에서는 상대오차가 불안정해 부호와 영점 위치를 봅니다.

중심에서 18.3 mm 떨어진 기준점의 구형 가속도는 원통형보다 **5.90%** 큽니다.
[Elder 등 5.2절·그림 6](https://arxiv.org/html/1603.06587v1#S5.SS2)의 **18%**와는
**12.1%p** 차이가 남습니다. 원인을 확인하려면 두 계산의 벽·물질 처리와 측정점
정의를 대조하고 독립적인 해법으로 검증해야 합니다. 실제 장치는 구의 중심이
치우쳐 있고 관통 구멍도 있습니다. 위 계산은 형상만 분리한 비교이며,
실험 지도는 문헌의 3차원 장치 예측을 사용합니다.

### 원자와 bulk probe

작은 균일 구형 probe의 크기·밀도·국소 장에서 leading-order screening response를
추정합니다. 기준 조건에서 반지름 `100 μm`, 밀도 `2200 kg/m³`의 bulk probe는
`Q_t≈0.274`입니다. Cs 원자핵을 사용한 classical self-screening 진단에서는
상한 적용 전 응답이 약 `6.87×10⁵`로, `Q_t=1`인 atomic probe와 일치합니다.
원자가 주변 장에 완전히 반응하는 반면, bulk probe는 차폐로 응답이 줄어듭니다.
이 비교는 probe를 넣기 전 장에 국소 응답을 적용한 작은 probe 근사입니다.

## 지구–달과 태양계의 관측 가능성

제5힘이 태양 방향 가속도에 추가하는 성분을 `a5,E`, `a5,M`으로 두고,
공통된 태양 거리 `d=1 au`에서

$$
\eta_{EM}\equiv\frac{a_{5,E}-a_{5,M}}{a_{N,\odot}}
\simeq2\beta^2Q_\odot(Q_E-Q_M)(1+m_{\rm env}d)e^{-m_{\rm env}d}
$$

를 계산합니다. `m_env d`는 일관된 자연단위로 평가합니다.
태양·지구·달을 균일한 구로 두고, 공통 은하 환경 밀도 `10⁻²¹ kg/m³`의
equilibrium field에서 leading-order response를 구합니다.

[Williams 등(2012)](https://arxiv.org/abs/1203.2150)의 LLR 결과에 보고된
불확실성 `1.3×10⁻¹³`을 관측 감도의 비교 척도로 사용합니다.
`Λ=2.4 meV, β=1`에서 `η_EM≈−5.43×10⁻²⁰`이며, 이 불확실성의 약
**4.18×10⁻⁷배**입니다.

![가정한 환경에서의 지구–달 differential signal과 LLR 불확실성 비교](figures_physical/solar_observability.png)

색은 `|η_EM|/(1.3×10⁻¹³)`입니다. 회색은 `m_env d<0.1`, 각 천체의 상한 적용 전
response `<0.1`, `φ_env/M_c<10⁻³`인 장거리·차폐 근사 조건을 벗어난 영역입니다.
다른 곡선은 환경 밀도를 기준값의 0.1배·10배로 바꾼 민감도 비교입니다.
실제 LLR 분석은 뉴턴 조석 성분과 상대론적 효과를 포함한 기준 궤도에 대해
추가 신호를 적합합니다. 여기서는 가정한 환경에서 신호가 발표된 불확실성에
비해 얼마나 큰지를 평가합니다.

**왜 결합상수가 커져도 신호가 작아질까요?** 밀도와 반지름이 고정되고 세 천체가
모두 차폐되면 `Q_i ∝ Λ^(5/2) β^(−3/2)`입니다. `η_EM`은 `β² Q_sun (Q_E−Q_M)`에
거리 감쇠 인자를 곱한 값에 비례합니다. 따라서 장거리 극한에서 `η_EM ∝ Λ⁵/β`가 되어,
결합상수를 두 배로 늘릴 때 신호는 약 절반이 됩니다.

태양계의 density contrast는 고립 구 725점 격자보다 훨씬 큽니다. 해당 격자의
정확도를 천체에 그대로 적용하지 않고, 환경 장과 천체 response에 대한 후속
검증을 별도 과제로 둡니다.

### 왜 힘이 커도 궤도에서 구별되지 않을 수 있나요?

모든 물체에 같은 비율의 정확한 역제곱 추가 힘이 작용하면,

$$
a=-\frac{GM(1+\alpha)}{r^2},\qquad GM_{\rm fit}=GM(1+\alpha).
$$

궤도에서 적합한 `GM`은 두 성분의 합을 흡수합니다. 합성 데이터에 `r⁻²` 모형을
적합해 제거하면 공통 역제곱 성분은 부동소수점 정밀도까지 사라지고,
유한 작용 범위의 예는 거리별 잔차를 남깁니다. 이 검사는 **물체별 응답 차이,
거리 의존성, 독립적인 중력 매개변수 정보**가 관측에서 갖는 역할을 보여 줍니다.
합성 입력의 `α=0.01`은 이 구조를 보이는 예시 진폭입니다.

## 고립 구의 비교 분석: 근사는 어디서 실패하나요?

### 계산과 비교 모형

`D=φ_∞/M_c→0`에서 `δ=ρ_c/ρ_∞=10²–10⁵`, `μ=m_∞R=10⁻³–0.3`의
`25×29=725`개 로그 격자를 풉니다. 내부·외부를 별도 subdomain으로 나누어
표면의 장과 기울기를 matching하고, 유한 외부 경계에는 asymptotic Robin
condition을 둡니다. SciPy `solve_bvp`의 4차 collocation method를 사용합니다.
기본 외부 경계는 `160R`, 허용오차는 `2×10⁻⁴`입니다.

총 source 질량에 대해 scalar charge와 뉴턴 가속도를 정규화합니다.
원거리 tail의 장 값과 기울기에서 구한 두 charge estimator를 교차 검사하고,
직접 계산한 비선형 기울기를 국소 가속도의 기준값으로 사용합니다.
장에 미치는 영향을 무시하는 작은 probe에 대해 `β=Q_t=1`로 비교하며, 각 해에서
`1.02R–20R`의 **71개 거리**를 평가합니다.

- Long-range thin-shell parameter `ε_th`는 장 값과 뉴턴 퍼텐셜로 정의합니다.
  기하학적 shell thickness와의 관계에는 내부 유효질량 보정이 들어갑니다.
- `q=√max(1−2ε_th,0)`로 정한 모형의
  **active-shell volume fraction**은 `Q_MS=V_shell/V_source=1−q³`입니다.
- `exp(−μ)Q_MS` control model과 active-shell integral을 비교해 추가 radial
  weighting의 효과를 분리합니다.
- Surface-amplitude와 center-point model은 동일한 tail 정규화에서 비교하는
  서로 다른 근사 가설입니다. 같은 해의 좌표 기준만 바꾸면 계수도 함께 변환됩니다.

### 주요 수치 결과

| 결과 | 저장된 격자에서의 값 |
|---|---|
| Control model과 active-shell integral의 charge 오차 10% 이내 | 각각 `723/725`개 |
| 수치 charge를 원거리 공식에 넣었을 때 `1.5R`의 가속도 최대 오차 | `16.6%`, 10% 초과 `100/725`개 |
| 같은 공식의 `5R` / `10R` 최대 오차 | `3.85%` / `1.84%` |
| 모든 조건이 10% 목표를 만족하기 시작하는 첫 표본 거리의 최댓값 | 약 `2.25R` |
| 선택한 16점 정밀 검사: 기본 계산 대비 국소 힘 최대 변화 | `0.0026%` |
| 위 정밀 검사에서 직접 힘의 기본 분류 변경 | `0`개 |

`2.25R`은 그 거리부터 `20R`까지 **더 먼 모든 표본**에서 목표를 유지하는
첫 표본 거리의 최댓값입니다. 연속적인 거리 전체의 오차 한계를 확인하려면
추가 표본 검사가 필요합니다. 두 shell model의 비슷한 정확도는 이 격자에서
finite volume과 point-source Yukawa factor의 역할을 보여 줍니다.

장거리 charge 근사의 경험적 조건 `ε_th<0.1`, `m_cR>10`, `μ<0.035`를
통과한 17개 격자점과 별도로 계산한 12개 로그 중점에서는 charge 오차가
10% 이내였습니다. 이 조건의 검증 범위는 해당 표본들입니다.

![Asymptotic charge로부터 예측한 근거리 힘의 오차와 거리별 적용 범위](figures/force_validity_map.png)

기존 [`detectability_map.png`](figures/detectability_map.png)는
`α=|a5|/aN`인 **5th force ratio의 수치적 분류 지도**로 읽습니다.
기본값 `α*=0.01`, `r=1.5R`에서 numerical-charge tail과 직접 힘의 분류가
2개 점에서 다릅니다. 여기의 기준값은 근사의 판정 민감도를 살피기 위한
선택입니다. 실험과의 비교에는 앞 절의 발표된 가속도 상한과 LLR 불확실성을 사용합니다.

## 코드와 데이터 안내

### 정확도 역전

[이론과 독립 해법](crossover.py) · [검증과 집계](run_crossover.py) · [그림](crossover_figures.py) · [테스트](../tests/test_crossover.py) · [보고서용 수치](results/crossover/numbers.tex)

### 실제 단위 분석

| 파일 | 역할 |
|---|---|
| [`physical_inputs.json`](physical_inputs.json) | 물리 입력·실험 상한·관측 불확실성·문헌 위치 |
| [`physical_model.py`](physical_model.py) | 단위 변환, FVM/Newton 장 해법, probe response, 태양계 예측 |
| [`run_physical_study.py`](run_physical_study.py) | 물리적 매개변수 계산·검증·표·지표·TeX 수치·그림 생성 |
| [`physical_figures.py`](physical_figures.py) | 저장된 물리 결과의 그림 렌더링 |
| [`results/physical/physical_metrics.json`](results/physical/physical_metrics.json) | 핵심 수치·실행 환경·입력 사본·소스 해시 |
| [`results/physical/lab_projection.csv`](results/physical/lab_projection.csv) | 실험실 1092점의 예측·근사 진단·상한 비교 |
| [`results/physical/mesh_audit.csv`](results/physical/mesh_audit.csv) | 13점 격자 세분화 검사 |
| [`results/physical/probe_response.csv`](results/physical/probe_response.csv) · [`chamber_profiles.npz`](results/physical/chamber_profiles.npz) | Probe 크기별 응답, 기준점의 장·가속도 분포 |
| [`results/physical/solar_diagnostic.csv`](results/physical/solar_diagnostic.csv) | 환경 밀도별 지구–달 관측 감도 진단 |
| [`results/physical/gm_degeneracy.csv`](results/physical/gm_degeneracy.csv) | `GM` 적합 뒤 남는 합성 가속도 잔차 |
| [`results/physical/physical_numbers.tex`](results/physical/physical_numbers.tex) | 영·한 문서가 공유하는 자동 생성 수치 |
| [`axisymmetric.py`](axisymmetric.py) | 축대칭 유한요소 조립, 감쇠 Newton 방법, 중앙면 가속도 |
| [`run_observability.py`](run_observability.py) · [`observability_figures.py`](observability_figures.py) | 교차점 계산과 형상 비교, 그림·보고서 수치 생성 |
| [`threshold_roots.csv`](results/observability/threshold_roots.csv) | 26개 Λ × 두 해상도의 교차점, 판정, 잔차, 이동률 |
| [`geometry_audit.csv`](results/observability/geometry_audit.csv) · [`equatorial_profiles.csv`](results/observability/equatorial_profiles.csv) | 격자·표면값·높이 검사 및 중앙면 분포 |
| [`metrics.json`](results/observability/metrics.json) · [`numbers.tex`](results/observability/numbers.tex) | 교차점·형상 지표, 입력 해시와 보고서 수치 |
| [국문 형상 분석](geometry_ko.tex) · [영문 형상 분석](geometry_en.tex) | 보고서 8.6절의 해법·검증·문헌 비교 |

### 고립 구 분석과 문서

| 파일 | 역할 |
|---|---|
| [`thin_shell_model.py`](thin_shell_model.py) | 두 영역 BVP, scalar charge, 직접 가속도, 근사식 |
| [`study_analysis.py`](study_analysis.py) · [`run_study.py`](run_study.py) | 오차·거리·기준값 민감도 분석과 재현 파이프라인 |
| [`study_figures.py`](study_figures.py) · [`render_korean_figures.py`](render_korean_figures.py) | 공통 데이터에 기반한 영·한 그림 |
| [`results/thin_shell_scan.npz`](results/thin_shell_scan.npz) · [`CSV`](results/thin_shell_scan.csv) | 725점의 charge·71개 거리의 직접 힘(NPZ), charge·수렴 진단(CSV) |
| [`results/local_force_scan.csv`](results/local_force_scan.csv) · [`force_distance_summary.csv`](results/force_distance_summary.csv) | 국소 힘과 거리별 오차 통계 |
| [`results/threshold_sensitivity.csv`](results/threshold_sensitivity.csv) | 여러 수치 기준값에서의 분류 변화 |
| [`results/stratified_domain_audit.csv`](results/stratified_domain_audit.csv) · [`gate_validation_midpoints.csv`](results/gate_validation_midpoints.csv) | 정밀 영역 검사와 경험적 charge 조건의 별도 검증점 |
| [`results/study_metrics.json`](results/study_metrics.json) · [`study_numbers.tex`](results/study_numbers.tex) | 지표·실행 환경과 자동 생성 문서 수치 |
| [`physical_study_en.tex`](physical_study_en.tex) · [`physical_study_ko.tex`](physical_study_ko.tex) | 보고서에 포함되는 실제 단위 분석 본문 |
| [`physical_slides_en.tex`](physical_slides_en.tex) · [`physical_slides_ko.tex`](physical_slides_ko.tex) | 발표자료 본문과 발표자 노트 |
| [`slide_preamble.tex`](slide_preamble.tex) · [`slide_plots.tex`](slide_plots.tex) | 공통 표와 그래프. `results/crossover/`와 `results/reversal/`의 CSV에서 그래프를 그립니다. |
| [`report_preamble.tex`](report_preamble.tex) · [`slide_preamble.tex`](slide_preamble.tex) · [`study_references.tex`](study_references.tex) | 공통 문서 설정과 참고문헌 |

## 재현 절차

모든 명령은 **저장소 루트**에서 실행합니다. Python 3.12가 CI 기준이며,
수치 의존성은 [`requirements.txt`](../requirements.txt)에 있습니다.

### 1. 환경 준비와 단위 테스트

Windows PowerShell:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m unittest discover -v
```

Linux/macOS에서는 `python3 -m venv .venv`를 사용하고, 이후 Python 경로를
`.venv/bin/python`으로 바꿉니다. 단위 테스트는 소수의 해석해·BVP·문헌 재현
계산과 회귀 검사를 수행하며, 전체 매개변수 격자를 다시 계산하지 않습니다.

### 2. 저장된 결과로 PDF 4종만 빌드

필수 도구는 `latexmk`, XeLaTeX, `pgfplots`, Poppler `pdfinfo`이며, 한국어 문서에는
`Noto Serif CJK KR`, `Noto Sans CJK KR` 글꼴과 한국어 TeX 패키지가 필요합니다.
Linux 설치 항목은 [문서 CI](../.github/workflows/documents.yml)에 명시되어 있습니다.

```powershell
.\.venv\Scripts\python.exe scripts/build_study_documents.py
```

- 영·한 보고서와 발표자료를 각각 새 임시 디렉터리에서 강제 컴파일합니다.
- 수치 스캔과 그림 생성을 호출하지 않으며, 빌드 도구 자체는 Python 표준
  라이브러리만 사용합니다.
- PDF는 `output/ci/study-documents/pdfs/`, 로그는 `output/ci/study-documents/logs/`,
  `build-report.json`은 `output/ci/study-documents/`에 저장됩니다.
- 저장소에 포함된 PDF는 자동으로 덮어쓰지 않습니다. 결과 확인 후 배포할
  PDF를 명시적으로 교체합니다.

개별 문서를 원본 위치에 빌드할 때는 다음과 같이 실행합니다.

```powershell
Set-Location Thin_Shell_Study
latexmk -xelatex -interaction=nonstopmode -halt-on-error thin_shell_report.tex
latexmk -xelatex -interaction=nonstopmode -halt-on-error thin_shell_report_ko.tex
latexmk -xelatex -interaction=nonstopmode -halt-on-error thin_shell_presentation.tex
latexmk -xelatex -interaction=nonstopmode -halt-on-error thin_shell_presentation_ko.tex
```

### 3. 실제 단위 분석 재계산

다시 저장소 루트에서 실행합니다.

```powershell
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_physical_study
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_observability
```

첫 명령은 실험실 1092점과 태양계 진단, probe response, 문헌 benchmark와 격자 검사,
표·그림·공유 TeX 수치를 갱신합니다. 영역당 셀 수는 `--cells-per-region`으로 지정하며
기본값은 `480`입니다. 두 번째 명령은 물리 입력과 코드 해시를 확인한 후 교차점과
챔버 형상을 계산합니다. 저장된 물리 결과가 최신이면 두 번째 명령만 실행해도 됩니다.
두 명령 모두 고립 구의 기존 725점 스캔은 실행하지 않습니다.
재계산은 저장된 결과를 덮어쓰므로 수치 비교 후 PDF를 다시 빌드합니다.

저장된 물리 결과의 그림만 다시 만들 때는 다음을 사용합니다.

```powershell
.\.venv\Scripts\python.exe -m Thin_Shell_Study.physical_figures
.\.venv\Scripts\python.exe -m Thin_Shell_Study.observability_figures
```

### 4. 고립 구 725점 보조 연구 재계산

```powershell
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_study --workers 4 --force
```

`--force`는 전체 스캔을 다시 계산합니다. 이를 빼면 스키마·모형·설정 해시가
일치하는 캐시를 사용하며, 불일치하면 재계산합니다. 캐시를 사용해도 별도의
reference·정밀 검사와 그림·문서 수치 생성은 수행합니다.

수치적 분류 기준을 바꾸는 예:

```powershell
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_study --threshold 0.001
```

이 명령은 고립 구 분석의 그림·지표·문서 수치를 갱신합니다. 기본 결과로
돌아가려면 `--threshold 0.01`로 다시 실행합니다. 모든 표본이 기준값의 한쪽에
있어 교차 경계가 없으면 해당 이동량은 JSON에서 `null`입니다.
한국어 그림만 다시 만들 때는 기존 결과의 기준값을 읽습니다.

```powershell
.\.venv\Scripts\python.exe -m Thin_Shell_Study.render_korean_figures
```

### 5. 임계 거리 계산과 그림 재현

저장된 격자의 코드·설정·Python 및 라이브러리 버전이 일치하면 기존 725개 해를 그대로 읽습니다.
`StaleScanError`가 발생하면 4단계에서 격자를 다시 생성해 주세요. 캐시에 있는 원래 해를 이 단계에서 덮어쓰지 않습니다.

```powershell
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_crossover
.\.venv\Scripts\python.exe -m Thin_Shell_Study.crossover_figures
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_reversal
.\.venv\Scripts\python.exe -m Thin_Shell_Study.reversal_figures
```

`run_reversal`은 `run_crossover`에서 생성한 두 CSV와 저장된 725점 격자를 읽습니다. 29개 문헌 비교점, 80개 지수 검증점, 12개 고밀도 점, 8개 극한 검증점은 별도로 계산합니다. 위 네 단계를 마친 뒤 2단계의 문서 빌드를 실행합니다.

## 자동 검증의 범위

| 작업 | 실행 조건과 검사 | 전체 스캔 재실행 |
|---|---|---|
| [수치 CI](../.github/workflows/numerics.yml) | 루트·하위 폴더 README, Python·의존성·물리 입력 JSON·저장된 물리 결과·임계 거리 결과·고립 구 NPZ·해당 워크플로 변경 시 Ubuntu/Windows, Python 3.12 단위 테스트 | 없음 |
| [문서 CI](../.github/workflows/documents.yml) | 루트·하위 폴더 README, `Thin_Shell_Study/**`·문서 빌드 도구·관련 테스트·해당 워크플로 변경 시 영·한 PDF 4종을 XeLaTeX로 빌드 | 없음 |
| `run_physical_study` | 명시적으로 실행할 때 실제 단위 분석을 재계산 | 실험실 1092점 등 |
| `run_observability` | 저장된 실험실 표로 교차 구간을 정하고 비선형 해를 다시 계산 | 26개 Λ × 두 해상도, 별도 챔버 비교 |
| `run_reversal` | 일반화·문헌 근사·극한식·수축 조건 및 민감도 비교 | 원래 격자를 읽고 추가 검증점만 재계산 |
| `run_crossover` | 기존 격자와 168개 추가 조건의 예측 및 기준 거리 대조 | 기존 격자 재사용, 역전 및 추가 검증점 정밀 해석 |
| `run_study --force` | 명시적으로 실행할 때 고립 구 분석을 재계산 | BVP 725점 |

두 워크플로는 관련 PR 변경과 `main` push에 반응하며, 문서 CI는 수동 실행도
지원합니다. README만 바꿔도 두 CI가 실행되며, TeX만 바꾸면 문서 CI가 실행됩니다.
README 감지 패턴은 `README*`와 `**/README*`입니다. 수치 테스트는 저장된 물리
결과와 코드·입력·그림 생성기의 정규화한 소스 해시를 비교하고, 문헌 정규화
계수·기준 `Λ`·LLR 불확실성의 입력 연결도 회귀 검사합니다.
[추가 검증](../tests/test_observability.py)은 축대칭 해석해, 구형 해법 간 비교,
경계 탐색과 적용 조건, 지구–달 신호의 비례 관계 및 CSV·JSON·TeX 수치의 일치를 검사합니다.

문서 CI는 종료 상태, 최종 로그의 미정의 참조·누락 문자/글꼴, PDF 생성과
페이지 정보를 검사합니다. PDF·로그·`build-report.json`은 Actions artifact로
7일간 보관하며, 실패한 경우에도 가능한 진단 로그를 올립니다.
전체 매개변수의 재현, 배포 PDF와 최신 소스의 내용 일치, 시각적 배치와
과학적 해석은 별도 검토 대상입니다.

## 피드백 반영과 남은 과제

| 받은 피드백 | 현재 반영한 내용 | 후속 과제 |
|---|---|---|
| 수치 방법·직접 구현·코드 검증 | FVM/Newton 구현, BVP 설정 공개, 초기 RK4/RK45·해석해 검증 | 더 넓은 매개변수의 오차 검사 |
| 단위·유효질량·`β`의 물리적 의미 | SI/eV 변환, `λ_C`, 실제 장치 입력과 결합상수의 연결 | 우주론·양자 보정 등과 결합한 허용 영역 |
| 실제 검출 감도와의 비교 | 발표된 원자 간섭계 상한과 LLR 불확실성에 대한 지도 | 후속 실험별 장치·신호 모형 적용 |
| 근사 오차가 실험 해석에 미치는 영향 | 두 해상도의 상한 교차점과 중심이 일치하는 챔버 비교 | 문헌의 18%와 차이 규명, 비대칭 장치의 3차원 해석 |
| Atom과 bulk sensor의 차이 | 실제 크기·밀도·국소 장에서 `Q_t` 계산 | 두 물체가 장에 미치는 영향의 동시 계산 |
| 지구·태양계에서 구별되는 신호 | Fifth-force differential acceleration과 `GM` degeneracy | 대기·태양풍·은하 환경 연결, 다체 장과 궤도력 재적합 |
| 복잡한 궤적을 chaos로 해석한 주장 | 초기 정적 자율 1차원 모형의 integrability에 맞게 수정 | 현재 연구는 근사 오차·관측량 분석에 집중 |

상세 대응과 근거 파일은 [`feedback_coverage.json`](feedback_coverage.json)에 있습니다.
초기 1차원 코드와 보고서, Term Progress Check는 현재 연구와 구분하여 보존합니다.

## 주요 참고문헌

- Khoury & Weltman (2004), [Chameleon Fields](https://doi.org/10.1103/PhysRevLett.93.171104),
  [Chameleon Cosmology](https://doi.org/10.1103/PhysRevD.69.044026): 차폐 메커니즘과 구형 response.
- Tamaki & Tsujikawa (2008), [Revisiting Chameleon Gravity](https://doi.org/10.1103/PhysRevD.78.084028):
  유한 내부 유효질량과 thin-shell/no-shell matching.
- Hamilton et al. (2015), [Atom-Interferometry Constraints on Dark Energy](https://doi.org/10.1126/science.aaa8883):
  기준 실험의 측정 방식과 발표된 가속도 상한.
- Elder et al. (2016), [Chameleon Dark Energy and Atom Interferometry](https://arxiv.org/abs/1603.06587):
  §5.1 구대칭 benchmark, 식 (18)의 빈 챔버 계수, 식 (19)의 3차원 장치 예측.
- Williams et al. (2012), [Lunar Laser Ranging Tests of the Equivalence Principle](https://arxiv.org/abs/1203.2150):
  지구–달 differential signal과 비교하는 관측 불확실성.

후속 실험과 추가 이론 문헌은 [`study_references.tex`](study_references.tex)에,
채택한 수치 입력의 출처 위치는 [`physical_inputs.json`](physical_inputs.json)에 모았습니다.
