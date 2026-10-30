# Wu 입력 연결 및 유전자 사전 점검

2026-10-29. 원자료 구조 감사 완료. SpatialTX 점수 및 병리 대비 효과량은 아직 계산하지 않았다.

## 확보한 자료

Zenodo record 4739739의 metadata, filtered_count_matrices, spatial 아카이브를 workspace anchorbench/wu2021에 보존했다. 발현 155,703,418 bytes, 공간 54,282,871 bytes. 세 파일 모두 공식 API의 크기와 MD5에 일치한다. SHA256과 원본 URL은 같은 폴더의 input_audit.json에 기록했다.
원자료는 앱 저장소·ZIP·GitHub에 넣지 않았다. 공개 API는 license.id=cc-by-4.0이다.

## 형식 주의사항

발현 아카이브의 내부 파일 18개는 .gz 확장자를 갖지만 실제 payload는 gzip이 아닌 일반 텍스트다. gzip magic bytes로 판별했으며 원본 이름이나 내용은 변경하지 않았다.
features.tsv.gz는 유전자 symbol 1열이다. Ensembl ID/feature type을 갖는 표준 3열로 오인하지 않는다. ID 변환이나 alias 대체는 하지 않았다.
이 자료를 기존 GUI importer에 그대로 넣어 성공한다고 검증한 것은 아니다. 별도 감사 스크립트가 실제 형식을 읽었다.

## 연결 검사 결과

| 검체 | metadata 및 matrix spot | feature 수 | 조직 밖 spot |
|---|---:|---:|---:|
| 1142243F | 4784 | 28402 | 0 |
| 1160920F | 4895 | 28402 | 0 |
| CID4290 | 2432 | 19237 | 6 |
| CID4465 | 1211 | 19237 | 0 |
| CID44971 | 1162 | 19237 | 2 |
| CID4535 | 1127 | 19237 | 2 |

6검체 전부 metadata-only barcode=0, counts-only barcode=0, 좌표 누락=0. 검체 내부 barcode 중복 없음. Matrix Market 차원 및 기록된 entry 수가 실제 내용과 일치했다. 전체 기록값에서 비유한·음수·비정수 count 없음. pixel 좌표는 유한했다.
이는 숫자/연결 구조 검증이며 실제 이미지와 좌표가 시각적으로 정합된다는 증거는 아니다. 같은 matrix 좌표 entry의 중복까지 검사한 것은 아니다.
조직 밖 10개는 모두 원문 Classification=NA이며 주 비교 Lymphocytes/Stroma에 포함되지 않는다. off_tissue_audit.json으로 별도 확인했다.

## 유전자 coverage

6검체 모두 C 6/6, S 6/6, H 12/12, V 12/12가 feature 목록에 있다. 이는 feature presence이며 spot별 충분한 검출이나 추론 적격성을 뜻하지 않는다. 프로그램별 positive spot 수와 중복 symbol 여부는 input_audit.json에 별도 기록했다.
예: IFNG의 positive spot 수는 검체 순서대로 20, 42, 3, 53, 10, 24다. 검출 희소성을 모델 오류나 면역 부재로 단정하지 않는다. S 프로그램의 높은 검출과 C 프로그램의 낮은 검출이 Direction에 미치는 영향은 이후 결과 해석에서 드러내야 한다. 이 관찰을 이유로 유전자나 가중치를 바꾸지 않는다.

## 병리 annotation 근거와 제한

연구자 기관에 게시된 원 논문 PDF의 검색 색인에는 전문 유방병리의가 Loupe 4.0.0으로 spot을 주석했다는 방법이 있다.
https://unclineberger.org/peroulab/wp-content/uploads/sites/1008/2022/01/scRNAseq-Human-BC-Landscape-Wu-NATGEN-2021.pdf
원 논문: https://pmc.ncbi.nlm.nih.gov/articles/PMC9044823/

원 논문 검색 내용은 네 검체 CID4535/CID4290/CID44971/CID4465와 별도 실험실에서 처리한 1142243F/1160920F를 설명한다. 병리 annotation과 Stereoscope deconvolution은 구분해서 다뤄야 한다.
이번 도구에서는 PMC 본문 captcha, 출판사 리디렉션, PDF 크기 제한, Europe PMC XML 서버 오류로 전체 방법 원문 검토가 제한됐다. 따라서 위 사항은 원 논문 검색 근거로만 기록하며 맹검·완전 독립성 확인 완료라고 하지 않는다. 발현 추론 label을 병리 ground truth로 대체하지 않는다.

## 분석 전 계획 보완 v0.2

점수 열람 전 발견한 조직 밖 spot 처리 규칙을 추가한다. 1차 파일럿에서는 in_tissue=1을 명시적으로 선택하여 총 15,601 spot을 계산 입력으로 삼고, 제외한 10개의 ID/사유를 보존한다. 원본은 유지한다.
주 대비는 기존처럼 정확한 Lymphocytes 대 Stroma이며 혼합 label은 병합하지 않는다. 조직 안의 다른 label은 배경 계산 입력에 남기되 주 대비에는 사용하지 않는다. 이 구분은 유전자별 z-score의 기준 집단에 영향을 줄 수 있어 명시한다.
소규모 기술 파일럿은 병리 annotation 맹검 여부 미확인을 제한으로 명시해야 하며, 이를 독립 확증 검증으로 승격하지 않는다. 주석 출처 상세 검토, 이미지 좌표 확인, count 변환 검증 이후 고정 설정으로 점수 계산한다.

## 재현 파일

- anchorbench/audit_wu_inputs.py: 원본 체크섬, 차원, barcode/좌표, count domain, feature coverage 검사
- anchorbench/check_wu_off_tissue.py: 조직 밖 spot의 병리 label 대조
- anchorbench/wu2021/input_audit.json: 검체별 검사와 입력 provenance
- anchorbench/wu2021/off_tissue_audit.json: 제외 후보 목록

현재 0.69 계산 엔진·버전·ZIP은 변경하지 않았다. 과거 문서의 발현/좌표 미확인 사항은 이번 기록으로 갱신하지만, 생물학적 외부 검증은 여전히 미완료다.
