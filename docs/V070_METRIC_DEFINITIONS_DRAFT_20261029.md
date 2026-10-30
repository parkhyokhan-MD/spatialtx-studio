# 0.7 지표 정의서 초안

2026-10-29. 0.69-internal 코드에 근거한 연구용 정의. 새 계산법 또는 임상 기준을 승인하는 문서가 아니다.

## 사용자에게 먼저 설명할 내용

Balance는 선택한 두 프로그램의 상대적 균형, Activity는 별도 비중심화 발현 입력의 총량, Direction은 그 비중심화 입력에서의 상대적 우세 방향이다. 이 값은 세포 수, 치료 효과, 정상 여부의 직접 측정값이 아니다.

## 계산 정의와 입력 구분

기호 Cs, Ss는 기존 signed C/S 필드다. Ca, Sa는 유효한 선택 유전자의 전처리 후·유전자별 z-score 이전 평균이다. 서로 다른 입력이므로 B를 Direction의 분자로 그대로 넣지 않는다.

| 지표 | 현재 계산 | 해석과 한계 |
|---|---|---|
| Balance B / 기존 R | Cs − Ss | 기본 설정에서 유전자별 spot 간 z-score의 프로그램 평균 차이. 양수는 C측 상대 우세. 절대 면역량이나 직접적인 샘플 간 농도가 아님 |
| Activity A | Ca + Sa | 두 프로그램의 비중심화 신호 총량. 비음수·유한 입력 필요. 입력 스케일, 검출 및 측정 깊이에 영향을 받을 수 있음 |
| Direction D | (Ca − Sa)/(A + epsilon), A > epsilon | C측이면 양수, S측이면 음수. 낮은 활동의 균형과 높은 동시 활동을 이것만으로 구분하지 못함 |
| CA strength | A − abs(Ca − Sa) = 2 min(Ca, Sa) | 양측에 공통으로 존재하는 신호 강도. 동일 세포의 동시 활성이라는 증거는 아님 |
| CA fraction | CA strength/(A + epsilon), A > epsilon | 총 활동 중 균형 잡힌 양측 성분의 상대량. Activity와 함께 읽음 |
| H | hypoxia-associated expression field | 유전자 발현 맥락이며 산소 분압 직접 측정이 아님 |
| V | endothelial/angiogenic expression proxy | 내피/혈관 관련 발현 맥락이며 혈류·혈관 기능 직접 측정이 아님 |

Cs/Ss는 옵션에 따라 프로그램 평균 뒤 정규화·평활화가 적용될 수 있다. 기본 raw_mean이라는 옵션 이름도 원시 count 평균이 아니라 유전자별 z-score 평균을 유지한다는 의미다.
Ca/Sa에는 중심화·평활화·음수 clipping·offset을 추가하지 않는다. raw_counts 옵션은 log1p를 적용하지만 라이브러리 크기 정규화를 추가하지 않는다.
H/V는 raw_mean, z_score_mean, rank_quantile 계산 구분과 raw 요약/표시 필드를 기록해야 한다. H/V 결과라는 이름만으로 동일한 score domain으로 합치지 않는다.

## QC와 변화 해석

기본 epsilon은 1e-9이며 낮은 Activity로 Direction/CA fraction이 정의되지 않으면 NaN을 유지한다. 이는 정상 또는 0이 아니다.
현재 기본 Direction/CA 추론 gate는 각 시점에서 정의된 spot 30개 이상, 유효 Activity 입력 대비 정의 비율 80% 이상을 요구한다. 이는 엔지니어링 기준이며 생물학적으로 최적임을 입증한 기준이 아니다.
지표별 QC와 Pre/Post 양쪽 적격성을 확인한다. 검체 비교 가능성과 지표별 QC는 별도 층이다.
변화는 Post − Pre 기술 비교다. 등록되지 않은 절편의 spot별 변화 또는 인과적 치료 효과로 해석하지 않는다.
Context dependence의 새 p/FDR는 공간 null이 보정되기 전까지 미제공이다. spot 수를 독립 환자 수로 간주하지 않는다.

## 0.7에서 확인할 질문

1. 병리 영역과 기존 신호 사이에 재현 가능한 관계가 있는가?
2. spot 수·유전자 coverage·전처리·이웃 설정에 따라 관계가 얼마나 달라지는가?
3. 대표 지표를 고르기 전에, 정보가 중복되는 지표와 독립적으로 도움이 되는 지표를 구분할 수 있는가?

정상범위, 호전 임계값, 임상 위험도, 새 종합점수는 정의하지 않는다.
공간 Interface/Diffuse 지표의 별도 정의서는 후속 코드 감사 항목으로 남긴다. 본 문서는 모든 지표를 포괄하지 않는다.

## 구현 근거

- spatialtx_desktop/workflow.py: score_adata, _normalize_program_fields
- spatialtx_desktop/reliability/core.py: compute_axis_reliability
- spatialtx_desktop/reliability/models.py: ReliabilityConfig
- spatialtx_desktop/graph/context.py: ContextFieldConfig, _score_matrix, 기본 H/V gene sets
- spatialtx_desktop/comparative/metrics.py: context 계산 및 raw 요약 연결

앱 코드·점수·버전·기존 ZIP은 이 문서 작성으로 변경하지 않았다.
