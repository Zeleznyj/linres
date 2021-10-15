from analyze_res import read_result
import pandas as pd
import sys
import os

elec_const=0.00000000000885
hbar=6.582119569E-16
coeff=100*hbar/elec_const

def plot_optical_spectrum(filename='linres_out', directory='.', mode='cond', dump_as=None,
    gamma=0,fermi=0):
    # optcond_formulae=[101,102,103,104]
    opt_real_formula=[101,103]
    opt_imag_formula=[102,104]
    if not os.path.exists(directory+'/'+filename):
        raise Exception('File does not exist.')
    result=read_result(dire=directory,fil=filename)
    print('read file:'+directory+'/'+filename)
    print(result)

    xline=[]
    datalines=[]
    id_fml_r=None
    id_fml_i=None
    for id_fml, formula in enumerate(result['Formula']):
        if int(formula) in opt_real_formula:
            id_fml_r=id_fml
        if int(formula) in opt_imag_formula:
            id_fml_i=id_fml

    if (id_fml_r is not None) or (id_fml_i is not None):
        if len(xline) == 0:
            xline=[float(omg) for omg in result['Omega']]
        data={}
        data['energy']=xline
    if mode=='cond':
        labels_r=['re_xx','re_yy', 're_zz','re_xy','re_yz', 're_zx']
        labels_i=['im_xx','im_yy', 'im_zz','im_xy','im_yz', 'im_zx']
        id1=[0,1,2,0,1,2]
        id2=[0,1,2,1,2,0]
        if id_fml_r is not None:
            for il,lname in enumerate(labels_r):
                line=[]
                for iw,omg in enumerate(xline):
                    line.append(float(result[id_fml_r,gamma,fermi,iw,id1[il],id2[il]]))
                data[lname]=line
        if id_fml_i is not None:
            for il,lname in enumerate(labels_i):
                line=[]
                for iw,omg in enumerate(xline):
                    line.append(float(result[id_fml_i,gamma,fermi,iw,id1[il],id2[il]]))
                data[lname]=line
        df=pd.DataFrame(data)
        df=df.set_index('energy')
    elif mode=='perm':
        labels_r=['re_xx','re_yy', 're_zz','re_xy','re_yz', 're_zx']
        labels_i=['im_xx','im_yy', 'im_zz','im_xy','im_yz', 'im_zx']
        id1=[0,1,2,0,1,2]
        id2=[0,1,2,1,2,0]
        if id_fml_i is not None:
            for il,lname in enumerate(labels_r):
                line=[]
                for iw,omg in enumerate(xline):
                    if (iw==0):
                        continue
                    line.append(-float(result[id_fml_i,gamma,fermi,iw,id1[il],id2[il]])*coeff/omg)
                data[lname]=line
        if id_fml_r is not None:
            for il,lname in enumerate(labels_i):
                line=[]
                for iw,omg in enumerate(xline):
                    if (iw==0):
                        continue
                    line.append(float(result[id_fml_r,gamma,fermi,iw,id1[il],id2[il]])*coeff/omg)
                data[lname]=line
        data['energy']=xline[1:]
        df=pd.DataFrame(data)
        df=df.set_index('energy')
    elif mode=='she':
        labels_r=['re_xy','re_yz', 're_zx']
        labels_i=['im_xy','im_yz', 'im_zx']
        spin=[0,1,2]
        id1=[1,2,0]
        id2=[2,0,1]
        if id_fml_r is not None:
            for il,lname in enumerate(labels_r):
                line=[]
                for iw,omg in enumerate(xline):
                    line.append(float(result[id_fml_r,gamma,fermi,iw,spin[il],id1[il],id2[il]]))
                data[lname]=line
        if id_fml_i is not None:
            for il,lname in enumerate(labels_i):
                line=[]
                for iw,omg in enumerate(xline):
                    line.append(float(result[id_fml_i,gamma,fermi,iw,spin[il],id1[il],id2[il]]))
                data[lname]=line
        df=pd.DataFrame(data)
        df=df.set_index('energy')
    elif mode=='she_perm':
        labels_r=['re_xy','re_yz', 're_zx']
        labels_i=['im_xy','im_yz', 'im_zx']
        spin=[0,1,2]
        id1=[1,2,0]
        id2=[2,0,1]
        if id_fml_i is not None:
            for il,lname in enumerate(labels_r):
                line=[]
                for iw,omg in enumerate(xline):
                    if (iw==0):
                        continue
                    line.append(-float(result[id_fml_i,gamma,fermi,iw,spin[il],id1[il],id2[il]])*coeff/omg)
                data[lname]=line
        if id_fml_r is not None:
            for il,lname in enumerate(labels_i):
                line=[]
                for iw,omg in enumerate(xline):
                    if (iw==0):
                        continue
                    line.append(float(result[id_fml_r,gamma,fermi,iw,spin[il],id1[il],id2[il]])*coeff/omg)
                data[lname]=line
        data['energy']=xline[1:]
        df=pd.DataFrame(data)
        df=df.set_index('energy')
    else:
        print('Not implemented.')
        return None
    if dump_as is None:
        return df
    filename=filename.split('.')[0]
    filename=filename+'_spectrum'
    if dump_as=='pickle':
        df.to_pickle(directory+'/'+filename+'.pkl')
    elif dump_as=='csv':
        df.to_csv(directory+'/'+filename+'.csv')
    elif dump_as=='json':
        df.to_json(directory+'/'+filename+'.json')
    return df

if __name__=="__main__":
    args = sys.argv
    plot_optical_spectrum(filename='linres_out', directory='.', mode=args[1], dump_as='csv')