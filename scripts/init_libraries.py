"""Create empty literature stores if missing. No fetching."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]/"src/literature"
sys.path.insert(0,str(root))
from lit import db
(root/"libs").mkdir(exist_ok=True)
for library in db.LIBRARIES:
    dest=root/"libs"/(library+".sqlite")
    if not dest.exists():
        db.open_library(dest,library).close()
        print("Created",dest)
    else:
        print("Already exists",dest)
