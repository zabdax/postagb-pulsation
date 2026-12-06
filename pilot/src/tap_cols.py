import requests
u = "https://irsa.ipac.caltech.edu/TAP/sync"
q = "SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='ztf_objects_dr24'"
r = requests.get(u, params={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":q}, timeout=120)
print(r.status_code); print(r.text[:3000])
