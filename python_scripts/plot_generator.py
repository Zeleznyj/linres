from analyze_res import read_result
import pandas as pd

def plot_optical_spectrum(filename='linres_out', directory='.', mode='cond', dump_as=None):
    # optcond_formulae=[101,102,103,104]
    opt_real_formula=[101,103]
    opt_imag_formula=[102,104]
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
                for i,omg in enumerate(xline):
                    line.append(float(result[id_fml_r,0,0,i,id1[il],id2[il]]))
                data[lname]=line
        if id_fml_i is not None:
            for il,lname in enumerate(labels_i):
                line=[]
                for iw,omg in enumerate(xline):
                    line.append(float(result[id_fml_i,0,0,iw,id1[il],id2[il]]))
                data[lname]=line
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