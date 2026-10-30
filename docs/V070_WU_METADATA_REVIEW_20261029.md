# Wu 2021 메타데이터 점검과 분석 전 계획

2026-10-29. 점수를 계산하기 전에 원본 메타데이터만 점검했다. 프로그램 코드·0.69 ZIP·GitHub는 변경하지 않았다.

## 출처와 보존

- 데이터: https://zenodo.org/records/4739739
- 공식 API: https://zenodo.org/api/records/4739739
- 파일: https://zenodo.org/api/records/4739739/files/metadata.tar.gz/content
- 인용: Wu 및 Swarbrick, A single-cell and spatially resolved atlas of human breast cancers, spatial transcriptomics data, Zenodo v1, DOI 10.5281/zenodo.4739739.
- API license.id: cc-by-4.0. 원저자와 DOI를 명시하고 변환/변경을 구분한다. 논문·별도 파일의 조건까지 자동으로 동일하다고 가정하지 않는다.
- 크기 217,533 bytes. 공개 MD5 1d0b34ead70635c094ac74ac58a88d68과 일치.
- SHA256 beb8c05063f279fef805349ee8cc0714957576fbfb4af7c119dc46ec5cc8bea3.

workspace anchorbench/wu2021에 record.json, 원본 metadata.tar.gz, 파생 metadata_audit.json을 분리 보존했다. 원본 CSV를 수정하거나 재저장하지 않고 압축 파일에서 읽었다. 점검 스크립트는 anchorbench/audit_wu_metadata.py다. 원자료는 앱 저장소 바깥에 두었다.

## 실제 구조

CSV 6개, 합계 15,611행. 헤더가 없는 첫 열은 barcode 형태의 식별자이며 각 파일 안에서 비어 있거나 중복된 값이 없다. 다른 검체에서 같은 barcode가 재사용되므로 연결키는 patientid/검체 ID와 barcode의 조합으로 잡는다. 일부 파일은 subtype과 patientid의 열 순서가 다르므로 열 위치가 아닌 이름으로 읽어야 한다.

공통 열: barcode(원본 헤더 빈 문자열), nCount_RNA, nFeature_RNA, patientid, subtype, Classification.
각 파일은 하나의 patientid를 가진다. 이것만으로 원환자 독립성이나 치료 전후 관계까지 최종 검증한 것은 아니다.
Classification에 빈 문자열 2행과 문자 NA 10행이 있다. 0 또는 정상으로 바꾸지 않는다.

| 파일/검체 ID | 행 수 | subtype 원문 | Lymphocytes | Stroma | 두 순수 영역 각각 30 이상 |
|---|---:|---|---:|---:|---|
| 1142243F | 4784 | TNBC | 15 | 445 | 아니오 |
| 1160920F | 4895 | TNBC | 186 | 1132 | 예 |
| CID4290 | 2432 | ER | 0 | 122 | 아니오 |
| CID4465 | 1211 | TNBC | 0 | 73 | 아니오 |
| CID44971 | 1162 | TNBC | 81 | 134 | 예 |
| CID4535 | 1127 | ER | 69 | 169 | 예 |

여기의 0은 해당 원문 label의 행이 없다는 뜻이다. 생물학적 면역 부재를 뜻하지 않는다. 위 적격성은 metadata 단계의 최소 수 조건일 뿐, 점수 유효성 gate를 통과했다는 뜻이 아니다.

혼합 label 예: Invasive cancer + stroma + lymphocytes, Cancer trapped in lymphocyte aggregation, Normal glands + lymphocytes. 이들을 순수 Lymphocytes/Stroma에 임의 병합하지 않는다. TLS도 별도 label로 보존한다.

## 분석 전 프로토콜 v0.1

목적: 독립 병리 분류의 순수 Lymphocytes/Stroma 영역에서 기존 C/S 방향 신호가 어떻게 다른지 기술한다. 치료 효과·정상범위·암종별 성능 검증이 아니다.

1. 주 대비는 동일 검체의 원문 Classification == Lymphocytes 대 == Stroma로 고정한다. 다른 label을 주 대비에 넣지 않는다. 빈 값, NA, Artefact, Uncertain 등은 주 대비에서 제외하고 전체 분포·제외 수는 남긴다.
2. 주 지표 후보는 D의 영역별 중앙값 차이 median(D_Lymphocytes) − median(D_Stroma). 방향 가설은 양수지만 기본 C 프로그램은 세포독성 관련이며 모든 lymphocyte를 대표하지 않으므로 음수/무차이도 그대로 기록한다.
3. 보조 지표는 기존 B, Activity의 영역별 중앙값과 분포 및 coverage/QC다. Activity가 높은 것이 좋은 결과라는 가정은 두지 않는다. H/V를 이 label로 검증하지 않는다.
4. 검체별 양 영역 각각 유효 D 30개 이상 및 영역 내 유효 Activity 입력 대비 D 정의 비율 80% 이상을 계획 gate로 둔다. 0.69 기준을 빌린 보수적 운영 기준이며 병리 검증된 임계값은 아니다. 유효 Activity가 0이면 계산 불가다. invalid Activity 수와 전체 영역 대비 비율도 별도 보고한다.
5. 현재 metadata로는 최대 3검체가 후보이며 계산 후 줄어들 수 있다. 실패한 검체를 숨기거나 더 유리한 혼합 label로 교체하지 않는다.
6. 유전자 목록은 C=CD8A,CD8B,NKG7,PRF1,GZMB,IFNG; S=COL1A1,COL1A2,COL3A1,FN1,LUM,DCN. 데이터에 맞춰 바꾸지 않는다. 유전자 coverage를 먼저 기록한다.
7. count가 실제 정수 count임을 확인한 후 별도 파일럿 스크립트에서 raw_counts/log1p once로 명시한다. normalization=raw_mean, smoothing=none. 기존 비교 GUI의 미지원 옵션을 우회한 것처럼 표시하지 않는다. 코드 버전과 설정 해시를 기록한다.
8. 발현값 계산 전 모든 barcode를 sample+barcode로 정확히 연결한다. 일치·불일치·중복·좌표 누락 수를 보고하고 암묵적 교집합 필터나 행 순서 연결은 하지 않는다.
9. 검체별 효과량과 유효 수를 우선 보고한다. spot을 독립 환자로 풀링한 p-value나 정확도는 계산하지 않는다. 3검체를 보편적 검증 코호트로 부르지 않는다.
10. 기술 개발용 파일은 ID 사전순 첫 파일 1142243F로 지정한다. 이는 주 대비 최소 수 미달이며 결과 튜닝용이 아니다. 나머지도 같은 연구 출처라 독립 외부 검증 완료로 부르지 않는다.

이 계획은 metadata를 본 후, 점수는 보기 전에 작성한 내부 계획이다. 공개 사전등록이나 최종 승인된 검증 프로토콜은 아니다. 변경 시 이유와 점수 열람 여부를 기록한다.

## 점수 계산 전 남은 조건

- 논문 방법에서 병리 annotation의 작성자/과정과 전사체 결과로부터의 독립성을 확인한다.
- 환자-검체 대응과 절편 정보를 확인한다.
- filtered count/공간 파일과 barcode 정확 연결을 확인한다.
- 파일 이용 조건과 원저자 인용을 입력 manifest에 남긴다.

현 단계에서는 metadata 구조 확인만 완료했다. 유전자 coverage, 실제 입력 스케일, 발현/좌표 연결, 점수 결과, 외부 타당성은 아직 확인하지 않았다.
