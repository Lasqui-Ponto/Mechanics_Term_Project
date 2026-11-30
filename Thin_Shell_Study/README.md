# Chameleon Screening and Experimental Observability

기존 1차원 궤도 프로젝트에서 출발한 구대칭 수치 연구입니다. 1학기 원본과
`Term_Progress_Check/`는 이번 개정에서 변경하지 않습니다.

> 얇은 껍질 근사의 오차는 실제 실험이 제약하는 범위에 얼마나 영향을 주며,
> 지구·태양계에서는 어떤 관측량을 통해 추가 힘을 구별할 수 있는가?

## 보고서와 발표자료

| 자료 | English | 한국어 |
|---|---|---|
| 전체 보고서 | [PDF](thin_shell_report.pdf) · [TeX](thin_shell_report.tex) | [PDF](thin_shell_report_ko.pdf) · [TeX](thin_shell_report_ko.tex) |
| 최종 발표자료: 표지 포함 5쪽 | [PDF](thin_shell_presentation.pdf) · [TeX](thin_shell_presentation.tex) | [PDF](thin_shell_presentation_ko.pdf) · [TeX](thin_shell_presentation_ko.tex) |
| Google Slides용 발표자료 | [PPTX](thin_shell_presentation_en_google_slides.pptx) | [PPTX](thin_shell_presentation_ko_google_slides.pptx) |

Google Slides용 PPTX는 각 PDF 페이지를 고해상도 이미지 한 장으로 넣은
발표 전용 파일입니다. 수식·글꼴·그래프 배치를 보존하며, 내용 수정은 TeX
원본에서 진행합니다.

별도 마무리 슬라이드:
[Thank you / Any questions? (PPTX, 1쪽)](chameleon_thank_you.pptx).
기존 5쪽 발표자료 뒤에 붙이면 표지 포함 총 6쪽입니다. 하단 GitHub 링크는
코드·수치 결과·문서를 포함한 `agent/improve-chameleon-project` 브랜치로 연결됩니다.

앞선 진행 단계의 3쪽 자료는 별도로 보존합니다:
[Term Progress Check PDF](Term_Progress_Check/term_progress_check_ko.pdf) ·
[TeX](Term_Progress_Check/main.tex) ·
[첫 쪽 소개문](Term_Progress_Check/topic_intro_ko.txt) ·
[빌드 안내](Term_Progress_Check/BUILD.txt).

## 2026-11-28: 실제 단위와 실험 기준으로 확장

기존 725점 근사 검증을 보조 연구로 보존하고 다음 계산을 추가했습니다.

- **물리적 장 해:** 원천·잔류 기체·강철 벽·외부 공기의 네 영역을 실제
  크기와 밀도로 계산합니다. 새 구대칭 유한체적/Newton 해법은 껍질 두께나
  원천 전하를 입력하지 않습니다. SI/eV 변환의 독립 검사도 포함합니다.
- **먼저 문헌을 재현:** 빈 챔버 계수 `xi=0.5508`(문헌 0.55), 문헌과 같은
  구대칭 조건의 가속도 `5.083e-10 m/s²`(문헌의 반올림값 `5.0e-10`)를
  얻었습니다. 이 비교에는 3차원 결과에 맞추는 보정을 사용하지 않았습니다.
- **실험 기준 지도:** Hamilton(2015)의 발표된 단측 95% 상한
  `a95=5.5e-6 m/s²`를 사용합니다. Elder(2016)의 실제 장치 3차원 예측 계수와
  조건부 진공 척도 법칙을 사용한 지도, 독립적인 구대칭 해, 구대칭 얇은 껍질
  예측을 구분합니다. 1092점 중 근사 진단을 통과한 938점만 해석합니다.
- **관측 척도에서의 근사 오차:** `Lambda=2.4 meV, beta=1000`에서 구대칭
  근사의 가속도 오차는 약 7.61%입니다. 구대칭 비선형 예측이 실험 상한을
  지나는 점에서 편향은 보고된 총 불확실성의 약 0.115배입니다.
- **원자와 bulk:** 이전의 직접 지정한 `Q_atom=1, Q_bulk=0.03` 도식과 달리,
  실제 크기·밀도·국소 장에서 응답을 추정합니다. 반지름 100 um, 밀도
  2200 kg/m³의 예시 탐침은 기준점에서 `Q_t=0.274`입니다. 이 비교는 여전히
  작은 탐침의 선도 근사이며 두 물체를 함께 푼 해는 아닙니다.
- **지구·태양계:** 지구--달의 태양 방향 차등가속도를 실제 발표된 LLR
  불확실성과 비교합니다. 공통 역제곱 추가 힘이 적합한 `GM`에 흡수되는 경우도
  수치적으로 확인합니다. 이 진단은 기존 725점 정확도를 천체 밀도로 외삽하지
  않으며 다체 장 계산이나 궤도력 재적합을 주장하지 않습니다.

### 새 지도를 해석하는 범위

| 자료 | 기준 | 말할 수 있는 결론 |
|---|---|---|
| 기존 `detectability_map.png` | 예시 `alpha=0.01` | **5th force ratio 분류**, 실험 검출 지도가 아님 |
| `figures_physical/laboratory_projection.png` | 실제 발표된 가속도 상한 | **과거 장치에 근거한 조건부 민감도**. 문헌 3D 정규화와 독립 구대칭 해를 구분 |
| `figures_physical/solar_observability.png` | 발표된 LLR 불확실성 | **가정한 환경과 선도 차폐 근사의 관측 가능성 진단**. 새 배제 결과가 아님 |

실험 지도에서 회색은 허용 영역이 아니라 근사 진단을 통과하지 않아 판정을
보류한 영역입니다. 진단에 쓰는 1% 등의 값은 근사 조건이며 검출 임계값이
아닙니다. 파란 영역도 다른 실험을 포함한 현재의 전역 허용 영역이 아닙니다.
2019년·2022년 등 후속 실험은 장치와 신호 모형이 다르므로 감도 숫자만 바꿔
같은 곡선으로 취급하지 않습니다.

실제 near/far 실험에서 원천은 옆으로 이동합니다. 따라서 구대칭 해의 서로
다른 두 반지름에서 가속도를 빼서 측정 신호를 재현했다고 해석하지 않습니다.
실제 원통형 장치의 완전한 독립 계산은 여전히 남은 과제입니다.

### 새 분석만 재현

저장소 루트에서 실행합니다. 원래 725개 계산은 다시 실행하지 않습니다.

```powershell
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_physical_study
.\.venv\Scripts\python.exe -m unittest discover -v
.\.venv\Scripts\python.exe scripts\build_study_documents.py
```

`physical_inputs.json`은 입력과 출처, `physical_model.py`는 물리적 계산,
`run_physical_study.py`는 별도 재현 파이프라인입니다. 산출물은
`results/physical/`와 `figures_physical/`에 저장합니다. 실험 입력·코드의
정규화한 소스 해시를 기록하고 단위 테스트에서 오래된 결과를 감지합니다.
문헌 정규화 계수와 기준 $\Lambda$는 `elder2016` 입력에서 예측값·경계 계산으로
전달하며, LLR 불확실성은 태양계 지도의 색·등고선·범례에 공통 적용합니다.
기본값과 다른 입력을 사용하는 회귀 테스트로 이 연결을 검사합니다.
`physical_study_en.tex`/`physical_study_ko.tex`와 `physical_slides_*.tex`는
기존 두 보고서와 전체 발표자료에 포함됩니다. 두 언어는 같은 데이터와 그림을
사용하고 수치 매크로는 자동 생성합니다. Term progress 자료는 별개입니다.

수치 검증은 기준점 13개의 격자를 두 배로 늘려 최대 약 0.167%의 가속도 변화를
확인했습니다. 이것은 실제 장치 형상 오차나 모든 매개변수에서의 연속 오차
한계를 보증하지 않습니다. 피드백별 이행 근거와 남은 한계는
`feedback_coverage.json`에 구분해 기록했습니다.

## 보존한 고립 구 보조 연구

## 2026-10-19 개정의 핵심

- 힘비 지도의 수치적 기준값은 비선형 BVP의 **직접 기울기**입니다. 먼 거리에서 추출한 전하를 근거리 유카와 공식에 넣은 값은 별도의 근사로 비교합니다.
- 725개 BVP마다 `1.02R`에서 `20R`까지 71개 거리의 국소 힘을 저장합니다. 점근 전하 자체를 사용해도 `1.5R`의 힘은 최대 약 16.6% 차이가 나며, 100개 점에서 오차가 10%를 넘습니다. 최대 오차는 `5R`에서 약 3.85%, `10R`에서 약 1.84%입니다.
- 활성 껍질 적분과 `exp(-mu) * Q_MS` 대조군은 모두 723/725개 점에서 전하를 10% 이내로 예측합니다. 추가 반지름 가중치가 정확도 향상에 필수적이라고 주장하지 않습니다.
- 얇은 껍질 매개변수는 `epsilon_th`로 표기합니다. 이를 실제 기하학적 껍질 두께와 정확히 동일시하지 않습니다.
- 기본 임계값 `alpha_star=0.01`, `r=1.5R`에서 점근 꼬리와 직접 힘의 분류가 두 점에서 다릅니다. 임계값을 바꾸는 민감도 표도 함께 생성합니다.
- 정밀 검증 16점은 모서리, 전하 오차 경계, 근거리 힘 오차와 임계값 판정 변화를 포함합니다. 명목 계산과 정밀 계산의 국소 힘 차이는 최대 약 0.0026%이고, 직접 힘 판정은 모두 유지됩니다.

최신 정확한 값과 실행 환경은 `results/study_metrics.json`을 확인하세요. 위 수치는 기본 임계값으로 재현한 개정 결과이며, 로그 격자의 표본 통계입니다.

## 물리 모형과 해석 범위

`V(phi)=Lambda^5/phi`, `D=phi_infinity/M_c -> 0`, 정적 구대칭 계를 사용합니다.
입력은 `delta=rho_c/rho_infinity`와 `mu=m_infinity R`입니다. 전하 및 뉴턴 힘은 원천 물체의 총질량에 대해 정규화합니다. 힘 지도는 `beta=Q_t=1`인 작은 비되먹임 탐침을 가정합니다.

표면 진폭 모형과 중심점 모형은 **같은 꼬리 정규화에서 서로 다른 근사 가설**입니다. 좌표 기준을 바꾸는 것만으로 물리가 달라지거나 이론에 모호성이 생긴다고 해석하지 않습니다.

이 절의 고립 구 지도는 물리적 검출 가능성이나 배제곡선이 아닙니다. 새 물리적 분석은 이와 별도로 실제 크기·밀도·벽·실험 상한을 추가하며, 수행하지 않은 장치 계산과 탐침 되먹임을 명시적으로 구분합니다. 최초성이나 다른 퍼텐셜·형상에서의 보편적 정확도는 주장하지 않습니다.

## 코드와 자료

- `thin_shell_model.py`: 두 영역 BVP, 점근 전하, 직접 국소 힘, 전하 근사식
- `study_analysis.py`: 전하·거리별 힘 오차, 표본 유효성 거리, 임계값 판정
- `run_study.py`: 주사, 정밀 검증, 데이터·지표·문서 수치 생성
- `study_figures.py`: 영문·한국어 공통 그림 생성기
- `render_korean_figures.py`: 기존 결과의 임계값을 그대로 읽는 한국어 재렌더링
- `thin_shell_report.tex/.pdf`, `thin_shell_report_ko.tex/.pdf`: 영문·한국어 보고서
- `thin_shell_presentation.tex/.pdf`, `thin_shell_presentation_ko.tex/.pdf`: 영문·한국어 16:9 발표자료
- `presentation_notes_ko.md`: 한국어 발표 노트
- `report_preamble.tex`, `slide_preamble.tex`, `study_references.tex`: 공통 문서 설정과 참고문헌
- `../tests/test_thin_shell_study.py`: 해석적 극한, 근거리 힘, 임계값 및 캐시 회귀 테스트

주요 데이터:

- `results/thin_shell_scan.npz`: 725개 점의 전하 및 71개 거리의 직접 힘, 스키마·설정 해시
- `results/thin_shell_scan.csv`: 전하·근사식·수렴 진단
- `results/local_force_scan.csv`: `1.5R`의 직접 힘과 꼬리 힘, 기본 임계값 분류
- `results/force_distance_summary.csv`: 거리별 힘 오차 통계
- `results/threshold_sensitivity.csv`: 여러 임계값의 판정 변화
- `results/stratified_domain_audit.csv`: 긴 영역 및 정밀 계산과의 비교
- `results/gate_validation_midpoints.csv`: 경험적 전하 필터의 별도 검증점
- `results/reference_profiles.npz`: 두 언어 그림이 공유하는 장 분포·검증 곡선
- `results/study_metrics.json`: 지표와 실행 환경·소스 해시
- `results/study_numbers.tex`, `results/*table*.tex`: 지표로부터 자동 생성하는 문서 수치

## 재현

저장소 루트에서 가상환경과 의존성을 준비한 후 실행합니다.

```powershell
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_study --workers 4 --force
.\.venv\Scripts\python.exe -m unittest discover -v
```

첫 명령이 두 언어의 그림과 문서 수치까지 모두 생성합니다. `--force`를 빼면 현재 스키마·모형·주사 설정과 일치하는 캐시만 재사용하고, 일치하지 않으면 자동 재계산합니다. 언어별로 기본 임계값을 따로 두지 않습니다.

임계값 변경 예:

```powershell
.\.venv\Scripts\python.exe -m Thin_Shell_Study.run_study --threshold 0.001
```

모든 점이 임계값 위나 아래에 있어도 정상적으로 완료됩니다. 교차 등고선이 없으면 이동량은 JSON에서 `null`입니다. 이 명령은 현재 그림·지표·문서 수치를 선택한 임계값으로 갱신하므로, 기본 결과로 되돌리려면 `--threshold 0.01`로 다시 실행합니다.

한국어 그림만 재렌더링할 때:

```powershell
.\.venv\Scripts\python.exe -m Thin_Shell_Study.render_korean_figures
```

PDF는 `Thin_Shell_Study` 디렉터리에서 빌드합니다. TeX Live와 XeLaTeX, 한국어판에는 Noto Serif CJK KR 및 Noto Sans CJK KR 글꼴이 필요합니다.

```powershell
Set-Location Thin_Shell_Study
latexmk -xelatex -interaction=nonstopmode -halt-on-error thin_shell_report.tex
latexmk -xelatex -interaction=nonstopmode -halt-on-error thin_shell_report_ko.tex
latexmk -xelatex -interaction=nonstopmode -halt-on-error thin_shell_presentation.tex
latexmk -xelatex -interaction=nonstopmode -halt-on-error thin_shell_presentation_ko.tex
```

수치가 바뀌면 두 보고서와 발표자료를 모두 다시 빌드해야 PDF가 갱신됩니다. 원래 과목 제출물은 이 디렉터리 밖에 별도로 유지합니다.

## 자동 검증의 범위

| 검증 | 실행 조건과 내용 | 725개 전체 계산 |
|---|---|---|
| `numerics.yml` | Python·의존성·물리 입력 JSON·저장된 물리 결과·해당 워크플로 변경 시 Ubuntu/Windows, Python 3.12 단위 테스트. 소수의 해석적·BVP·물리 단위·문헌 재현 검사와 저장 결과의 소스 해시 검사를 포함합니다. | 실행하지 않음 |
| `documents.yml` | `Thin_Shell_Study/**`(TeX·그림·저장된 결과 포함), 문서 빌드 도구·테스트·해당 워크플로 변경 시 Ubuntu에서 PDF 4종을 XeLaTeX로 새로 빌드합니다. | 실행하지 않음 |
| 전체 연구 재현 | 사용자가 `run_study --workers 4 --force`를 명시적으로 실행합니다. 새 수치 결과와 그림·문서 수치가 생성되면 PDF도 다시 빌드합니다. | 실행함 |

두 자동 워크플로는 PR과 `main`의 관련 변경에 실행됩니다. 문서 워크플로에는 수동 실행(`workflow_dispatch`)도 정의되어 있습니다. TeX만 바꿔도 문서 검증이 실행되며, 기존 수치 테스트의 실행 조건과 Ubuntu/Windows 행렬은 유지합니다.

문서 작업은 `latexmk`, XeLaTeX, 한국어 TeX 패키지, `fonts-noto-cjk`, Poppler를 설치하고 `Noto Serif CJK KR` 및 `Noto Sans CJK KR` 글꼴을 확인합니다. 커밋된 그림과 수치 TeX 입력을 사용하며 `run_study.py`나 그림 생성기는 호출하지 않습니다. Python 수치 의존성 설치도 필요하지 않습니다.

각 문서는 임시 디렉터리에서 강제로 컴파일하므로 기존 PDF나 보조 파일만 보고 성공 처리하지 않습니다. 컴파일 종료 상태, 최종 로그의 미정의 참조·누락 문자, 생성 PDF의 페이지 정보를 검사합니다. 성공한 PDF와 문서별 로그·`build-report.json`은 Actions 실행의 `study-pdfs-...` artifact로 7일간 보관됩니다. 실패한 경우에도 가능한 진단 로그를 올립니다. 저장소의 PDF를 자동으로 덮어쓰거나 커밋하지는 않습니다.

같은 검사를 로컬에서 실행하려면 저장소 루트에서 다음을 실행합니다.

```powershell
.\.venv\Scripts\python.exe scripts\build_study_documents.py
```

결과는 `output/ci/study-documents/`에 저장됩니다. 이 검사는 **커밋된 입력의 컴파일 가능성**을 확인합니다. 최신 물리 코드로 725개 결과를 다시 계산했는지, 저장소의 기존 PDF와 내용이 동기화됐는지, 시각적 배치나 과학적 결론이 올바른지까지 보장하지는 않습니다. 이 범위는 전체 연구 재현 및 별도 검토로 확인해야 합니다.

## 유효성 경계를 읽을 때

`first_sampled_10_percent_radius`는 `20R`까지 더 먼 모든 **표본 거리**에서도 10% 목표를 유지하는 첫 표본입니다. 표본 사이의 연속적인 오차 한계나 `20R` 바깥의 보증이 아닙니다. 전하 필터의 17개 격자점·12개 중점 검사도 해당 영역의 경험적 결과입니다.
