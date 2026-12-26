"""Private SIKA 7 browser interface. Run python app.py, then visit localhost:8501."""
import io
import json
import math
import os
import re
import traceback
import zipfile
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
from matplotlib.figure import Figure
import sika7 as s

ROOT = Path(__file__).resolve().parent
PARAMS = 'H_cut psi_f alpha_f beta gamma GSI E_override z_ref R alpha_H mu k_cap k_override phi_b r_wet R_dry L_n L_0 soft u'.split()


def clean_input(body):
    p = dict(s.DEFAULTS, do_mc=False, do_sens=False, analyst='', notes='Browser analysis')
    for key in PARAMS:
        x = float(body[key])
        if not math.isfinite(x) or not 0 <= x <= 100000:
            raise ValueError('Check the value for ' + key)
        p[key] = x
    p['regime'] = str(body['regime'])
    if p['regime'] not in s.REGIME_NAME:
        raise ValueError('Choose a faulting regime.')
    if not 1 <= len(body['sets']) <= 15:
        raise ValueError('Enter 1 to 15 discontinuity sets.')
    p['project_name'] = 'SIKA browser run'
    p['sets'] = []
    for row in body['sets']:
        name = row['name'].strip()
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9 ._()/+-]{0,24}', name):
            raise ValueError('Use a short alphanumeric joint name, starting with a letter or digit.')
        p['sets'].append(dict(name=name, **{k: float(row[k]) for k in ('dip','dip_dir','JRC')}))
    if p['soft']>45 or p['psi_f']<=p['beta'] or max(p['alpha_H'],p['alpha_f'])>360:
        raise ValueError('Check the face and hillside angles, bearings and smoothing scale.')
    p['JRC0']=p['sets'][0]['JRC']
    s.validate(p)
    return p


def number(x):
    return float(x) if math.isfinite(x) else None


def compute(body, pack=False):
    p = clean_input(body)
    if pack:
        p.update(do_mc=True,do_sens=True)
    result = s.analyse(p)
    st = result['stress']
    if pack:
        with TemporaryDirectory() as dest:
            path=Path(dest)
            (path/'report.txt').write_text(s.text_report(result)+'\n'+'\n'.join(result['warnings']), encoding='utf-8')
            (path/'inputs.json').write_text(json.dumps(body,indent=2),encoding='utf-8')
            s.write_csv(result,dest,'run')
            for i,(title,plot) in enumerate(s.PLOTS[:6]):
                fig=Figure(figsize=(9,6.2),dpi=110)
                plot(fig,result)
                fig.savefig(path/(str(i+1)+'_'+plot.__name__+'.png'),dpi=220,bbox_inches='tight')
                fig.clear()
            buf=io.BytesIO()
            with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED) as z:
                for f in sorted(path.iterdir()):
                    z.write(f,f.name)
            return buf.getvalue()
    ans = {k:number(st[k]) for k in ['k','k_raw','Sv','SH','Sh','k_lo_adm','k_bound']}
    ans['sets'] = [dict(name=r['name'],valid=bool(r['valid']),**{k:number(r[k]) for k in
        ['K_planar','K_topple','M','sigma_n_eff','tau','phi_mob','SKI']}) for r in result['sets']]
    ans['wedges']=[dict(pair=r['pair'],valid_A=bool(r['valid_A']),valid_B=bool(r['valid_B']),
        **{k:number(r[k]) for k in ('plunge','trend','M_A','M_B','margin_daylight','margin_friction')})
        for r in result['wedges'] if r['slides']]
    ans['warnings']=result['warnings']
    return ans


class SikaBrowser(BaseHTTPRequestHandler):
    def respond(self, status, mime, body):
        self.send_response(status)
        self.send_header('Content-Type',mime)
        self.send_header('Content-Length',str(len(body)))
        self.send_header('Cache-Control','no-store')
        self.send_header('X-Content-Type-Options','nosniff')
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if self.path.split('?')[0] in ('/','/SIKA.html'):
            return self.respond(200,'text/html; charset=utf-8',(ROOT/'SIKA.html').read_bytes())
        self.send_error(404)

    def do_POST(self):
        if self.path not in ('/analyse','/export'):
            return self.send_error(404)
        if self.headers.get_content_type()!='application/json' or self.headers.get('Sec-Fetch-Site','same-origin') not in ('same-origin','none'):
            return self.send_error(403)
        try:
            size=int(self.headers.get('Content-Length','0'))
            if not 0<size<=30000:
                raise ValueError('Invalid project size.')
            body=json.loads(self.rfile.read(size))
            if self.path=='/export':
                return self.respond(200,'application/zip',compute(body,True))
            data=json.dumps(compute(body),allow_nan=False).encode()
            self.respond(200,'application/json',data)
        except (ValueError, KeyError, TypeError, ArithmeticError, s.InputError) as e:
            self.respond(400,'text/plain; charset=utf-8',str(e).encode())
        except Exception:
            traceback.print_exc()
            self.respond(500,'text/plain',b'Check the input and see the server log.')


if __name__=='__main__':
    port=int(os.environ.get('PORT','8501'))
    with HTTPServer(('127.0.0.1',port),SikaBrowser) as server:
        print(f'SIKA 7 at http://localhost:{port}')
        server.serve_forever()
