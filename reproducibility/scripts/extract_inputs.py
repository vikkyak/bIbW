"""Extract only audited inputs from the original NormWithPLS.zip; run at repo root."""
import argparse, hashlib, json, pathlib, zipfile, shutil
p=argparse.ArgumentParser(); p.add_argument("archive"); p.add_argument("--zeisel",action="store_true"); a=p.parse_args()
base=pathlib.Path("reproducibility"); target=base/"data"; target.mkdir(exist_ok=True)
with zipfile.ZipFile(a.archive) as z:
    for item in json.loads((base/"data_manifest.json").read_text()):
        if not (item["required"] or a.zeisel): continue
        dst=target/item["file"]; tmp=dst.with_suffix(dst.suffix+".part")
        if dst.exists():
            raise SystemExit(f"Refusing to overwrite {dst}; move it or verify separately.")
        with z.open(item["member"]) as src, tmp.open("wb") as out:
            shutil.copyfileobj(src,out)
        with tmp.open("rb") as f:
            digest=hashlib.file_digest(f,"sha256").hexdigest()
        if digest!=item["sha256"] or tmp.stat().st_size!=item["bytes"]:
            tmp.unlink(); raise SystemExit(f"Input mismatch: {dst}")
        tmp.rename(dst); print(f"Verified {dst}")
