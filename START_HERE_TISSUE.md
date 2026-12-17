# SpatialTX Studio v0.7.2 연구 미리보기 · 조직 대조
기존 Main Mapper와 별도로 Tissue Review를 추가했다. 공개 연구용 사전 릴리스이며 임상용으로 검증되지 않았다.

## 실행
- 소스 ZIP을 새 폴더에 풀고 Python 3.11 이상에서 install_desktop.bat, run_desktop.bat 순으로 실행한다. 긴 Windows 저장 경로를 피한다.
- 상단 **Tissue Review · W / 조직 대조**에서 한 절편을 분석한 후 열린 HTML에서 **W · 활동량 가중 경계**를 선택한다. 5%와 10%를 바꾸면서 기존 후보 우선, 기존 R 차이, 방향 차이와 비교할 수 있다. 공통 지원 범위를 선택하면 W를 계산할 수 있는 연결만 비교한다. W는 기본 패널의 중심화 전 입력을 사용하며, 기존 점수나 경계 후보를 변경하지 않는다. [점수 이론과 한계](SCORE_REVIEW.md)

## Main Mapper에서 이번 실행을 대조할 때
1. Main Mapper에서 입력 파일, C·S 유전자, 레이어와 분위수 등을 지정한다. 실행 전 ‘조직 대조 HTML 저장’을 체크하고 Run SpatialTX scoring + maps를 누른다.
2. Interpretation 탭에서 표본을 선택하고 ‘조직 대조 열기’를 누른다. 영상이 없으면 좌표만 표시한다. 모든 좌표, 방향 판단 보류 적용 R, 원래 R, 다음 점검 위치를 비교한다. 격자 재계산이나 학습 모델을 사용하지 않는다.
3. 원본 점수와 후보는 유지한다. 검토용 R_review는 영상 밖, 조직 밖, 양쪽 입력 0, 우세한 쪽 입력 0에서 보류한다. 각 조건은 겹칠 수 있다. 부호별 입력 0 집계에는 양쪽 입력 0도 포함된다. 자동 입력 판별은 잠정 결과이며 processed나 음수가 있는 입력은 검출 해석을 보류한다. 이미지 범위 통과만으로 조직 정합이 입증되지는 않는다.
4. 표본 폴더의 mapper_review.csv와 analysis_report.txt에서 점검한다. HTML 저장을 끄면 검토 CSV는 바코드 대신 0부터 시작하는 원본 행 번호를 사용한다. 켜면 mapper_review.html에 바코드와 영상이 내장되므로 결과 공유 시 주의한다. 좌표 중복, 배율 누락, 다중 절편 등으로 점검이 실패해도 Main Mapper 분석은 유지하고 오류 사유를 보고한다.

## 별도 Tissue Review에서 실험적으로 다시 계산할 때
- 위쪽 ‘Tissue Review · 조직 대조’를 누르고 단일 절편 H5AD 및 저장 폴더를 선택한다. 기존 선택이 하나면 자동으로 채워진다. 원본을 변경하지 않는다. 기본값은 표준 Visium이다. 정사각 격자는 직접 선택한다. HD 및 불규칙 단일세포 좌표는 이번 기능의 지원 대상이 아니다.
- X에는 음수가 없는 원시 정수 카운트, var_names에는 고유한 유전자 기호, obs_names에는 고유한 바코드가 필요하다. obs의 array_row와 array_col, obsm['spatial']의 전체 해상도 x,y가 필요하다. obs.in_tissue가 있으면 0/1을 사용한다. 스폿 지름과 배율은 uns['spatial'][library]['scalefactors']에서 읽는다. 영상이 없으면 영상 범위는 미확인으로 남는다. 지름이 없으면 원의 크기는 표시용이다.
- H&E 영상과 좌표를 눈으로 먼저 대조한다. 영상 범위 밖은 새 경로에서만 제외한다. 부분 촬영이거나 축과 배율이 잘못됐을 수 있으므로 결과를 보류하고 원본을 점검한다. 격자 연결은 한 칸을 넘지 않지만 인접 두 점 사이의 작은 조직 공백까지 확인하지는 않는다.
- 실행마다 tissue_시각 폴더에 review.html, spots.csv, edges.csv, qc.json을 저장한다. HTML은 영상을 내장한다. 검체와 바코드가 들어갈 수 있으므로 접근 권한을 관리한다. Main Mapper의 맞춤 유전자와 입력 레이어는 이 도구에 적용되지 않는다.
- 상피 대리 신호 E는 악성 세포를 특정하지 못한다. HER2ST 모델은 유방암 정사각 격자 연구용이며 기본으로 끈다. 이 모델은 8명 전체로 학습한 JSON 계수이며 다른 코호트에서 검증되지 않았다. 동일 8명에 대한 성능은 별도의 환자 분리 학습 코드로 평가한다. 모델을 사용해 기존 C/S/R 점수를 바꾸지 않는다.
- 미검출은 세포가 없다는 뜻이 아니다. 무신호 쪽에 우세 표시를 하지 않도록 R을 보류하며 두 축 중 한쪽만 검출된 방향도 신중히 해석한다. 점수가 낮은 절편은 후보가 없을 수 있다. 이 기능은 임상 결정에 사용하지 않는다.

## CLI
```
python -m spatialtx_desktop.tissue_cli sample.h5ad results
python -m spatialtx_desktop.tissue_cli breast.h5ad results --platform square --epithelial --her2-reference
```

## 재현
원자료는 https://github.com/almaan/her2st/tree/85df7411b987a7dec3feff9718b869a7a82091ec/data 에서 가져왔다. A1 B1 C1 D1 E1 F1 G2 H1의 ST-cnts/ID.tsv.gz, ST-spotfiles/ID_selection.tsv, ST-pat/lbl/ID_labeled_coordinates.tsv를 같은 폴더에 둔다. ST-imgs/환자/ID 아래의 HE jpg를 ID.jpg로 저장한다. 참조 논문은 https://pmc.ncbi.nlm.nih.gov/articles/PMC8516894/ 이다. 흑색종은 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9532669 의 10x filtered HDF5 변환본을 사용했다.
```
python benchmark_her2.py her2_data baseline
python benchmark_direction.py --raw her2_data w_results
python benchmark_heldout.py her2_data new_validation
python benchmark_melanoma.py GSM9532669_YUBOISE.h5ad new_validation/YUBOISE
python -m pytest tests
```
결과 경로는 비어 있는 새 폴더를 쓴다. 최초 평가 계획은 TISSUE_PROTOCOL.md에 있다. benchmark_heldout.py는 그 평가에서 양쪽 대조 공식이 기존 방식보다 떨어진 것을 확인하고 추가한 탐색적 실험이다. 표준화와 정규화 로지스틱 회귀는 각 회차 학습 환자만 사용한다. 모델은 각 스폿과 직접 이웃의 평활화 값에서 두 조직 구역을 구분하고 p_i(1-p_j)+(1-p_i)p_j로 연결을 정렬한다. 이는 보정된 경계 확률이 아니다. 출력 HTML의 레이어 비교는 전체 연결 순위이며 미확정, 다른 구역을 포함한다. 조건부 수치와 혼동하지 않는다.
