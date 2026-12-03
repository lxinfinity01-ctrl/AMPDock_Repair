"""Project-only PRODIGY runner; scientific dependencies supplied by pinned WSL env."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'prodigy-site'))
from prodigy_prot.predict_IC import main
main()
