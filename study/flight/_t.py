import json,datetime
from sim import GN; b=json.load(open('gains.json',encoding='utf8'))['gains']; c={**GN,**b,'krp':8.,'kat':3.8,'ktz':2.,'kyr':3.,'kya':1.3}
json.dump(dict(made=datetime.datetime.now().isoformat(timespec='seconds'),뜻='2차 맞춘 이득 (tune2.py, 맞춤용 씨앗 3,000,000번대). 판정 때 안 고침',gains={'0도':{**c,'fkr':10.,'fka':3.},'4도':{**c,'fkr':18.,'fka':2.}}),open('gains2.json','w',encoding='utf8'),ensure_ascii=False,indent=1)
