"""Render any checked analysis pose using the shared molecular output standard."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ampdock.analysis.figures import main
if __name__ == "__main__": main()
