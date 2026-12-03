# HINF 5001 Team 04: evidence before buying an AI mammography reader

Supplementary analyses of **public** data. No images were read, no AI product was run, and no radiologists were recruited by us. This does not replace a local validation study.

```
pip install -r requirements.txt
python src/00_download.py
python run_all.py
```

| Script | Purpose |
|---|---|
| `01_audit.py` | CBIS-DDSM metadata audit |
| `02_simulation.py` | Sample-size planning simulation (illustrative margins) |
| `03_leakage.py` | Row split versus patient split |
| `04_readers.py` | Reanalysis of public radiologist reads (with/without AI; VIPER) |
| `05_check_paper.py` | Check against published numbers |
| `06_figures.py` | Figures |

Full methods, results and data problems (Chinese): [REPORT.md](REPORT.md).

## Data (downloaded, not redistributed here)
- CBIS-DDSM, TCIA, CC BY 3.0, doi:10.7937/K9/TCIA.2016.7O02S9CY
- Ramli Hamid et al. 2025, PLOS ONE 20(5):e0322925; figshare doi:10.6084/m9.figshare.28529132, CC BY 4.0
- VIPER, DIDSR/viperData; Gallas et al. 2019, doi:10.1117/1.JMI.6.1.015501
