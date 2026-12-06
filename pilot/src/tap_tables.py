import requests
u = "https://irsa.ipac.caltech.edu/TAP/sync"
q = "SELECT table_name, schema_name FROM TAP_SCHEMA.tables WHERE table_name LIKE '%ztf%'"
r = requests.get(u, params={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":q}, timeout=120)
print(r.status_code)
print(r.text[:3000])
