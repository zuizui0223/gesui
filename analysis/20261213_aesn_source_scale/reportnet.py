#!/usr/bin/env python3
"""Read only the public national-delivery interface; never authenticate."""
import argparse,csv,hashlib,io,json,pathlib,re,zipfile
from playwright.sync_api import sync_playwright
URL="https://reportnet.europa.eu/public/dataflow/1043"
LIMIT=150_000_000
def sha(b):return hashlib.sha256(b).hexdigest()
def main(out):
    out.mkdir(parents=True,exist_ok=True);receipt=dict(status="SOURCE_ACCESS_STOP",url=URL,biology_outcomes_read=False,archives=[])
    try:
        with sync_playwright() as p:
            browser=p.chromium.launch(headless=True)
            ctx=browser.new_context(accept_downloads=True)
            page=ctx.new_page();resp=page.goto(URL,wait_until="domcontentloaded",timeout=60000)
            receipt["http_status"]=resp.status if resp else None
            page.get_by_text("Reference year 2022",exact=False).first.wait_for(timeout=40000)
            text=page.locator("body").inner_text(timeout=10000);(out/"public_page.txt").write_text(text)
            assert "Urban Waste Water Treatment Directive" in text and "Reference year 2022" in text
            rows=page.get_by_role("row").filter(has_text=re.compile(r"^\s*France\b"))
            if rows.count()!=1:
                receipt.update(status="STOP_FRANCE_ROW",matching_rows=rows.count());return
            row=rows.first;receipt["france_row"]=row.inner_text();(out/"france_row.html").write_text(row.inner_html())
            if "restricted" in receipt["france_row"].lower():
                receipt["status"]="STOP_RESTRICTED_PUBLIC_DELIVERY";return
            if "technically accepted" not in receipt["france_row"].lower():
                receipt["status"]="STOP_DELIVERY_STATUS";return
            for name in ["Descriptive data.zip","Spatial data.zip"]:
                control=row.get_by_text(name,exact=True)
                if control.count()!=1 or not control.is_visible():
                    receipt["archives"].append(dict(name=name,status="STOP_NO_UNIQUE_PUBLIC_DOWNLOAD"));continue
                try:
                    with page.expect_download(timeout=90000) as info:control.click(timeout=10000)
                    download=info.value
                    file=download.path();n=file.stat().st_size
                    assert n<=LIMIT,"archive exceeds 150MB processing cap"
                    raw=file.read_bytes();assert zipfile.is_zipfile(io.BytesIO(raw))
                    with zipfile.ZipFile(io.BytesIO(raw)) as z:
                        inventory=[]
                        for m in z.infolist():
                            if m.is_dir():continue
                            item=dict(name=m.filename,bytes=m.file_size,crc32=f"{m.CRC:08x}")
                            if m.file_size<=20_000_000 and m.filename.lower().endswith(".csv"):
                                with z.open(m) as f:line=f.readline(50000)
                                item["literal_header"]=line.decode("utf-8-sig",errors="replace").strip()
                            inventory.append(item)
                    receipt["archives"].append(dict(name=name,status="PUBLIC_ARCHIVE_INVENTORY",bytes=n,sha256=sha(raw),members=inventory))
                    download.delete()
                except Exception as ex:receipt["archives"].append(dict(name=name,status="DOWNLOAD_STOP",error=type(ex).__name__+": "+str(ex)[:500]))
            receipt["status"]="PUBLIC_DELIVERY_DISCOVERY_COMPLETE"
            browser.close()
    except Exception as ex:receipt["error"]=type(ex).__name__+": "+str(ex)[:700]
    finally:
        receipt["limits"]="2022 national public delivery only; no historical outlet match, no biological outcome, no raw archive rehosted."
        (out/"receipt.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
        print("REPORTNET_STATUS",json.dumps({**receipt,"archives":[{k:v for k,v in x.items() if k!="members"} for x in receipt["archives"]]},ensure_ascii=False),flush=True)
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--out",type=pathlib.Path,required=True);main(a.parse_args().out)
