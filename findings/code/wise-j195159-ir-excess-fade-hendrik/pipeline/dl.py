# Lädt NEOWISE-R Einzelmessungen für ein Feld (Kegel) über IRSA TAP (async)
import sys, time, requests, io, os
import pandas as pd
TAP="https://irsa.ipac.caltech.edu/TAP/async"
COLS="ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w1rchi2,w2rchi2,cc_flags,ph_qual,qual_frame,qi_fact,saa_sep,moon_masked,nb,na,w1sat,w2sat"
def query(adql, out, tries=3):
    for t in range(tries):
        try:
            r=requests.post(TAP,data={"QUERY":adql,"FORMAT":"csv","LANG":"ADQL","REQUEST":"doQuery","PHASE":"RUN"},allow_redirects=False,timeout=120)
            job=r.headers.get("Location") or r.url
            t0=time.time()
            while True:
                ph=requests.get(job+"/phase",timeout=60).text.strip()
                if ph in("COMPLETED","ERROR","ABORTED"):break
                if time.time()-t0>3600: raise RuntimeError("timeout")
                time.sleep(10)
            if ph!="COMPLETED": raise RuntimeError(ph+" "+requests.get(job+"/error",timeout=60).text[:300])
            d=requests.get(job+"/results/result",timeout=600).content
            df=pd.read_csv(io.BytesIO(d),dtype={"cc_flags":str,"moon_masked":str,"ph_qual":str})
            df.to_parquet(out); return len(df)
        except Exception as e:
            print("retry",t,e,file=sys.stderr); time.sleep(30)
    return -1
if __name__=="__main__":
    name,ra,dec,rad=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4])
    out=f"{sys.argv[5]}/{name}.parquet"
    if os.path.exists(out): sys.exit()
    t0=time.time()
    n=query(f"SELECT {COLS} FROM neowiser_p1bs_psd WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{rad}))=1",out)
    print(name,ra,dec,rad,n,round(time.time()-t0),flush=True)
