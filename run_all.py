import subprocess,sys,pathlib
h=pathlib.Path(__file__).parent/"src"
for s in ["01_audit","03_leakage","04_readers","02_simulation","05_check_paper","06_figures","07_uci_mass","08_uci_figure"]:
    print("==",s); subprocess.run([sys.executable,str(h/(s+".py"))],check=True)
