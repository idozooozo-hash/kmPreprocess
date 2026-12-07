# kmPreprocess — 검증 전 시험판

## 설치 전
R, openxlsx, dplyr, reticulate 및 RDKit이 설치된 Python 환경이 필요합니다. Python/RDKit은 R 패키지 설치만으로 자동 설치되지 않습니다. 기관별 환경에 맞게 별도로 준비해야 합니다.

R 콘솔에서 아래 명령으로 R 패키지 의존성을 설치합니다.

```r
install.packages(c("openxlsx", "dplyr", "reticulate"))
install.packages("C:/경로/kmPreprocess_0.0.1.tar.gz", repos = NULL, type = "source")
```

Windows에서 소스 패키지 설치에는 환경에 따라 Rtools가 필요할 수 있습니다.

```r
library(kmPreprocess)
preprocessing(
  input_path = "C:/data/endpoint",
  output_dir = "C:/data/preprocessed",
  python_path = "C:/path/to/python.exe"
)
```

입력은 3번 코드에서 정리한 template 엑셀 파일 또는 폴더, data_by_endpoint.Rdata입니다. 엑셀 입력은 3번에서 수행한 측정 조건 필터링과 통합이 완료되었다고 가정합니다. Rdata의 일반 SMILES 보조 정보는 해당 Rdata 사용 시에만 보존됩니다. 엑셀에 원래 SMILES 열이 없다면 복원할 수 없습니다.

출력은 Filtered, AI-ready, Excluded_samples입니다. 콘솔에 단계와 endpoint가 표시됩니다.

이 시험판은 R/RDKit 설치 및 실행 검증이 완료되지 않았습니다. 실제 데이터로 기준, 결측 처리, 단위, 결과를 검증하고 DESCRIPTION 유지관리자 정보와 이용 조건을 확정한 후 배포하십시오. 실험 데이터를 제공하지 않습니다.
