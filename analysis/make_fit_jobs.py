import json,glob,os
R='bo_dung_chung/tang_dg/bs1208/'
gan={}
for d in sorted(glob.glob(R+'succhua/thu_cpu/hinh/N*_84??')):
    if not os.path.isdir(d): continue
    N,seed=os.path.basename(d)[1:].split('_')
    pm=json.load(open(d+'/vm_phan_mien.json'))['phan_mien']['0']
    gan['%s_%s'%(N,seed)]={c:q for c,q in pm['mien'].items()}
for seed in ['8401','8402','8403','8404','8405']:
    pm=json.load(open(R+'vomay/kq/vm_pa_%s/vm_phan_mien.json'%seed))['phan_mien']
    pm=pm[sorted(pm.keys())[0]] if 'mien' not in pm else pm
    gan['50_%s'%seed]={c:q for c,q in pm['mien'].items()}

bad=0
for kq in glob.glob(R+'succhua/kq/sc_*_N*_*'):
    b=os.path.basename(kq).split('_'); N=b[2][1:]; seed=b[3]
    pm=json.load(open(kq+'/vm_phan_mien.json'))['phan_mien']['0']['mien']
    if pm!=gan['%s_%s'%(N,seed)]: bad+=1
print('khong_khop_gan',bad,len(gan))
viec=sorted({(k.split('_')[1],c,q) for k,m in gan.items() for c,q in m.items() if q>=1})
print(len(viec))
json.dump([dict(seed=s,ct=c,q=q) for s,c,q in viec],open('/tmp/cd_sc/viec_all.json','w'))
json.dump(gan,open('/tmp/cd_sc/gan_all.json','w'))
