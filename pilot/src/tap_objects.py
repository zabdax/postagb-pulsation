import requests
u = "https://irsa.ipac.caltech.edu/TAP/sync"
for ra, dec in [(68.2375,34.6033),(300.4980,32.7925),(353.1875,62.0803)]:
    q = ("SELECT TOP 20 oid, ra, dec, fid, nobs FROM ztf.ztf_objects_dr24 "
         "WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.5f,%.5f,0.02))=1" % (ra, dec))
    r = requests.get(u, params={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":q}, timeout=180)
    print("RA",ra,"status",r.status_code)
    print(r.text[:1500])
