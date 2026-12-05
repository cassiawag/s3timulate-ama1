import pandas as pd
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import itertools as it
from scipy import stats as st

## Setup functions
def setup_mpl():
    '''
    Makes matplotlib prettier
    '''
    mpl.rcParams['axes.spines.right'] = False
    mpl.rcParams['axes.spines.top'] = False
    mpl.rcParams['axes.labelsize'] = 14
    mpl.rcParams['axes.linewidth'] = 1.2
    mpl.rcParams['font.sans-serif'] = 'Helvetica'
    mpl.rcParams['xtick.labelsize'] = 12
    mpl.rcParams['ytick.labelsize'] = 12
    mpl.rcParams['xtick.major.width'] = 1.2
    mpl.rcParams['ytick.major.width'] = 1.2
    mpl.rcParams['figure.titleweight'] = 'bold'
    mpl.rcParams['figure.titlesize']= 14
    mpl.rcParams['legend.fontsize']=12
    mpl.rcParams['legend.title_fontsize']=14

def load_df(path):
    '''
    Loads df as pandas object.
    '''
    ftype = path.split('.')[-1]
    if ftype == 'tsv':
        sep = '\t'
    elif ftype == 'csv':
        sep = ','
    else:
        raise TypeError('Only csv or tsv allowed')
    with open(path,'r') as f:
        df = pd.read_csv(f,sep=sep)

    return df

def load(path):
    '''
    Loads dataset & sets up environment
    '''
    setup_mpl
    df = load_df(path)
    return df

## Replicate analysis functions
def plot_replicate(df, hue=None,log=False,label=None, cmap = 'viridis_r',path=None,title=None,c='cornflowerblue'):
    '''
    Plots replicate frequencies.
    Mandatory input:
        df = dataset
    Optional input:
        hue = column to color by
        log = True if hue should be mapped onto a log10 scale before mapping to coloring
        label = Label for hue. If not provided, will use hue.
        cmap = colormap in matplotlib
        path = path to output file.
        title = title figure
        c = color to use if hue is not provided.
        
    '''
    r,p = st.pearsonr(df[df.R2_MapFrac.notna()].R1_MapFrac,df.R2_MapFrac)
    
    if hue:
        filt = df[df[hue].notna()]
        if not len(filt):
            raise Exception(f'All values of {hue} are NA')
    
        if log == True:
            filt = filt[filt[hue]!=0]
            color = np.log10(filt[hue])
        else:
            color = filt[hue]

        if not label:
            label = hue
            
        if np.issubdtype(filt[hue], np.number):
            plt.set_cmap(cmap)
            fig,ax=plt.subplots(tight_layout=True)
            scat = ax.scatter(filt.R1_MapFrac, filt.R2_MapFrac, c=color,alpha=0.2)
            ax.set_aspect('equal', adjustable='box')
            cbar = plt.colorbar(scat,label=label)
            cbar.solids.set(alpha=1)

        else:
            groups = pd.unique(filt[hue])
            plt.rcParams["axes.prop_cycle"] = plt.cycler("color", plt.cm.rainbow(np.flip(np.linspace(0,1,len(groups)))))
            fig,ax=plt.subplots(tight_layout=True)
            for val in groups:
                grouped = filt.loc[filt[hue] == val,:]
                ax.scatter(grouped.R1_MapFrac, grouped.R2_MapFrac,alpha=0.2,label=val)
            ax.set_aspect('equal', adjustable='box')
            ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),title=label)
    else:
        fig,ax=plt.subplots(tight_layout=True,figsize=(4,4))
        ax.scatter(df.R1_MapFrac, df.R2_MapFrac, c=c,alpha=0.2)
        
    ax.set_xlabel('Freq in Replicate 1')
    ax.set_ylabel('Freq in Replicate 2')
    ax.set_ylim([-0.01,1.01])
    ax.set_xlim([-0.01,1.01])
    ax.text(x=0.1,y=0.9, s= f'Pearson Corr: {r:.3f}\np-value: {p:.3e}')
    
    if title:
        ax.set_title(title)
        
    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)
        
        
def plot_replicate_by_plate(df,path=None,maxcol=4,c='cornflowerblue'):
    '''
    Makes one figure with subplots of replicate frequencies for each plate in the dataset.
    Mandatory input:
        df = dataset
    Optional input:
        path = where to save
        maxcol = How many columns do you want in your figure grid?
        c = Hexcode or named matplotlib color.
    '''
    plates = df.plateName.unique()
    n = len(plates)
    if n <= maxcol:
        cols = n
        rows = 1
    else:
        cols = maxcol
        rows = int(np.ceil(n/maxcol))
        
    fig, ax = plt.subplots(ncols=cols,nrows=rows,tight_layout=True,figsize=(2*cols,2*rows),sharex=True,sharey=True)
    for i, plate in enumerate(plates):
        filt = df[df.plateName==plate]
        
        row = int(np.floor(i/maxcol))
        col = i % maxcol
    
        if n <= maxcol:
            loc = col
        else:
            loc = row,col
        ax[loc].scatter(filt.R1_MapFrac, filt.R2_MapFrac, c=c,alpha=0.2)
        ax[loc].set_ylim([-0.01,1.01])
        ax[loc].set_xlim([-0.01,1.01])
        ax[loc].set_title(plate)
                           
        if col == 0:
            ax[loc].set_ylabel('Freq in Replicate 2')
        
        if row == rows - 1:
            ax[loc].set_xlabel('Freq in Replicate 1')

    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)
        
def run_replicates(df, variables,labels=[],log10=[],by_experiment=False,by_plate=False,folder=None):
    '''
    Plots replicate frequencies colored by each variable in variables.
    
    If by_experiment = True, will also plot replicate frequencies for each experiment.
    If by_plate = True, will make a figure with subplots showing replicate frequencies for each plate.
    
    Mandatory input:
        df = dataset loaded as a pandas df
        variables = list of variables to color plots by
    Optional input:
        labels = list of human readable labels for each variable.
        log10 = list of True or False if variable should be colored on log scale.
        by_experiment = True or False.
        by_plate = True or False
        folder = path to save
    '''

    if not len(labels):
        labels = variables
    
    if not len(log10):
        log10 = [False*len(variables)]
    
    for var, lab, log in zip(variables,labels,log10):

        if folder:
            path = folder + 'replicateFreq_' + var + '.pdf'
        else:
            path = None
        try:
            plot_replicate(df,var,label=lab,log=log,path=path)
        except Exception as err:
            print(err)
            pass

    if by_experiment == True:
        expts = df['expt'].unique()
        for expt in expts:
            filt = df[df.expt == expt]
            if path:
                path = folder + 'replicateFreq_' + str(expt) + '.pdf'
            else:
                path = None
            plot_replicate(filt,path=path,title=expt)
            
            if by_plate == True:
                if path:
                    path = folder + 'replicateFreq_' + str(expt) + '_byplate.pdf'
                plot_replicate_by_plate(filt,path)

    elif by_plate == True:
        if path:
            path = folder + 'replicateFreq_byplate.pdf'
        plot_replicate_by_plate(df,path)

## Water contamination functions
def plot_water(df,path=None,c='cornflowerblue'):
    '''
    Plots the number of haplotypes with Water NTC and the number of contaminted water NTC per plate. 
    Returns list of plates with contaminated water controls.
    Mandatory input:
        df = dataset as pandas df
    Optional input:
        path = place to save figure.
        c = Hexcode or named mpl color for bars.
    '''
    plates = np.unique(df.plateName)
    types = df.col_type.unique()
    n_waters = [len(df.loc[(df.plateName==plate) & (df.col_type == 'water_ntc'),:]) for plate in plates]
    n_samples = [len(df.loc[(df.plateName==plate) & (df.col_type == 'water_ntc')]['s_Sample'].unique()) for plate in plates]
    fig,ax=plt.subplots(nrows=2,tight_layout=True,sharex=True)
    ax[0].bar(plates,n_waters,color=c)
    ax[0].set_ylabel('Number of Haplotypes\nDetected in NTC')
    ax[1].bar(plates,n_samples,color=c)
    ax[1].set_ylabel('Number of Samples\nWith Contaminated NTC')
    plt.xticks(rotation='vertical')
    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)
        
    contam = [plate for plate,n in zip(plates,n_samples) if n > 0]
    return contam

def plot_water_readDepth(df,path=None):
    '''
    Plots read depth distribution for haplotypes in contaminated water controls vs. samples.
    Mandatory input:
        df = yo dataset
        path = place to save figure
    '''
    types = np.flip(np.unique(df.col_type))
    plt.rcParams["axes.prop_cycle"] = plt.cycler("color", plt.cm.winter(np.linspace(0,1,len(types))))
    cnts = [np.log10(df.loc[df.col_type==value,'c_ReadCnt']) for value in types]
    fig,ax=plt.subplots(tight_layout=True)
    ax.hist(cnts,bins=30,label=types,stacked=True)
    ax.set_xlabel('log10(Haplotype Read Depth)')
    ax.set_ylabel('Count')
    ax.legend()
    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)
        
def run_water_contamination(df, showdata=False, folder=None):
    '''
    Plots bar graphs showing water contamination by plate. 
    Prints plates with water contamination.
    Plots distribution of read depth for haplotypes found in water NTC vs. samples.
    Mandatory input:
        df = yo dataset
    Optional input:
        display = True or False. Do you want display a df of contaminated water NTC?
        folder = folder to save figures in.
    '''
    if folder:
        path1 = folder + 'watercontamination.pdf'
        path2 = folder + 'watercontamination_readDepth.pdf'
    else:
        path1 = None
        path2 = None
    waterContam = plot_water(df,path1)
    plot_water_readDepth(df,path2)
    
    print('Plates with contaminated water controls:')
    for plate in waterContam:
        print(plate)
        
    if showdata == True:
        filt = df.loc[(df['col_type']=='water_ntc'),['s_Sample','h_popUID','c_ReadCnt','plateName','expt','c_InputNames']]
        with pd.option_context('display.max_rows', len(filt)):
            display(filt.sort_values(by='plateName'))
        
## Adjacent contamination functions
def getAroundMapper():
    '''
    Generates dictionary which maps well position to its adjacent wells.
    '''
    around = {}
    letters = ['A','B','C','D','E','F','G','H']
    for i, letter in enumerate(letters):
        for number in range(1,13):
            key = ''.join([letter,str(number)])#.zfill(2)])
            surrounds = []
            minus = False
            plus = False
            up = False
            down = False
            if number - 1 > 0:
                minus = True
                surrounds.append(''.join([letters[i],str(number-1)]))
            if number + 1 < 13:
                plus = True
                surrounds.append(''.join([letters[i],str(number+1)]))
            if i - 1 > -1:
                up = True
            if i + 1 < 8:
                down = True
            if up == True:
                surrounds.append(''.join([letters[i-1],str(number)]))
                if minus == True:
                    surrounds.append(''.join([letters[i-1],str(number-1)]))
                if plus == True:
                    surrounds.append(''.join([letters[i-1],str(number+1)]))
            if down == True:
                surrounds.append(''.join([letters[i+1],str(number)]))
                if minus == True:
                    surrounds.append(''.join([letters[i+1],str(number-1)]))
                if plus == True:
                    surrounds.append(''.join([letters[i+1],str(number+1)]))
            around[key] = surrounds
    return around

def getPlateMapper(df):
    '''
    Generates dictionary mapping plate to an integer.
    '''
    plates = df.plateName.unique()
    return dict(zip(plates,range(1,len(plates)+1)))
        
def get_shared(df,around,plateMapper):
    '''
    Calculates pairwise matrix of number of shared haplotypes for all samples in df.
    Returns matrix, another matrix of the same size with integers denoting the relationship of those samples,
    and a third matrix with integers which map to plate for comparisons when both samples are on the same 
    plate.
    
    This calculation scales exponentially with sample number, so can take a loooong time.
    Mandatory inputs:
        df = dataset
        around = dictionary mapping well position to a list of its adjacent wells.
        plateMapper = dictionary mapping plate to integer.
    '''
    filt = df[df.col_type=='sample']
    samples = filt['s_Sample'].unique()
    length = len(samples)
    shared = np.zeros((length,length)) ## Ones are on different plate
    relationship = np.ones((length,length))
    plate = np.zeros((length,length))
    for ((i,a),(j,b)) in it.combinations(enumerate(samples),2):
        A = filt.loc[filt.s_Sample==a,:]
        B = filt.loc[filt.s_Sample==b,:]
        Ahap = set(A.h_popUID)
        Bhap = set(B.h_popUID)
        n_shared = len(Ahap.intersection(Bhap))
        shared[i,j] = n_shared
        shared[j,i] = n_shared
        if A.plateName.values[0] == B.plateName.values[0]:
            plate[i,j] = plateMapper[A.plateName.values[0]]
            plate[j,i] = plateMapper[A.plateName.values[0]]
            if a != b:
                if 'wellR1' in A.columns:
                    if A.wellR1.notna().values[0]:
                        posA = A.wellR1.values[0]
                        posB = B.wellR1.values[0]
                        if posA==A.wellR2.values[0]:
                            if posB in around[posA]:
                                relationship[i,j] = 2 ## Adjacent
                                relationship[j,i] = 2 ## Adjacent
                            else:
                                relationship[i,j] = 3 # on same plate and not adjacent
                                relationship[j,i] = 3 # on same plate and not adjacent
                        else:
                            relationship[i,j] = 4 # Replicates are on the same plate
                            relationship[j,i] = 4 # Replicates are on the same plate
                    else:
                        relationship[i,j] = 5 # no position info
                        relationship[j,i] = 5 # no position info
                else:
                    relationship[i,j] = 5 # no position info
                    relationship[j,i] = 5 # no position info
            else:
                relationship[i,j] = 6 # samples are identical
                relationship[j,i] = 6 # samples are identical
    return shared,relationship, plate

def plot_shared(shared,relationship,plateMatrix,plate,plateMapper,path=None):
    '''
    Plots dataset distribution of shared haplotypes for samples on different plates, on the same plates but
    non-adjacent samples, and adjacent samples. Also plots this plates distribution of haplotypes for
    non-adjacent samples and adjacent samples. If well position info is not available, just plots the
    distribution for different plaets of the whole dataset, same plates of the whole dataset and this
    plate.
    
    Mandatory input:
        shared = pairwise matrix of number of shared haplotypes
        relationship = pairwise matrix specifying how pairs related
        plateMatrix = pairwise matrix with number for each plate if comparison is on same plate.
        plate = str of plate we're making a graph for.
        plateMapper = dictionary mapping plate to an integer to decode plateMatrix
    Optional input:
        path = path to save file
    '''
    triR = np.tril(relationship,k=-1)
    diffplate = shared[triR==1]
    triPlate = np.tril(plateMatrix,k=-1)
    plateComparisons = relationship[triPlate==plateMapper[plate]]
    if 5 in plateComparisons:
        sameplate = shared[(triR==2) | (triR==3) | (triR==5)]
        thisplate = shared[triPlate==plateMapper[plate]]
        aroundsamp = []
        thisaround = []
    else:
        sameplate = shared[triR==3]
        aroundsamp = shared[triR==2]
        thisplate = shared[(triPlate==plateMapper[plate]) & (triR==3)]
        thisaround = shared[(triPlate==plateMapper[plate]) & (triR==2)]
    most = int(np.amax(shared[triR!=6]))
    #labs = ["Different plate", "Same plate", "Adjacent samples", plate, plate + ' adjacent samples']
    labs = ["Different plate", "Same plate", plate, plate + ' adjacent samples']
    #data = [diffplate,sameplate,aroundsamp,thisplate,thisaround]
    data = [diffplate,sameplate,thisplate,thisaround]

    #colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd']
    colors = ['#1f77b4', '#ff7f0e', '#d62728', '#9467bd']

    
    trimmed_labs = [value for d,value in zip(data,labs) if len(d)]
    trimmed_data = [d for d in data if len(d)]
    trimmed_colors = [value for d,value in zip(data,colors) if len(d)]
    fig,ax = plt.subplots()
    ax.hist(trimmed_data,label=trimmed_labs,color=trimmed_colors,density=True,bins=most,align='left')
    ax.set_xlabel('Number of shared haplotypes')
    ax.set_ylabel('Density')
    ax.set_yscale('log')
    ax.set_title(plate)
    ax.legend(loc='center left', bbox_to_anchor=(1, 0.5))
    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)
        
def get_adj_people(df,around):
    '''
    Makes dataframe with the number of adjacent wells with a sample from the same person for all wells
    in plates with position info available.
    
    Mandatory inputs:
        df = dataset
        around = dictionary mapping well position to a list of its adjacent wells.
    '''
    plates = df['plateName'].unique()
    plateNames = []
    wells = []
    n_adj = []
    n_samePerson = []
    if 'wellR1' in df.columns:
        for plate in plates:
            filt = df[df['plateName'] == plate]
            if filt.wellR1.notna().values[0]:
                if filt.wellR1.values[0] == filt.wellR2.values[0]:
                    for k,v in around.items():
                        if k in filt['wellR1'].values:
                            wells.append(k)
                            n_adj.append(len(v))
                            person = filt.loc[filt['wellR1']==k,'subjectID'].values[0]
                            same = 0
                            for value in v:
                                if value in filt['wellR1'].values:
                                    peep = filt.loc[filt['wellR1']==value,'subjectID'].values[0]
                                    if peep == person:
                                        same += 1
                            n_samePerson.append(same)
                            plateNames.append(plate)
                else:
                    print(f'{plate} contains both replicates')
            else:
                print(f'{plate} does not have any well positions')
        new_df = pd.DataFrame({'plate':plateNames,'well':wells,'n_adjacent':n_adj,'n_samePerson':n_samePerson})
        return new_df
    else:
        print('Dataset does not have any well positions')
        return None

def plot_number_samples(f_df,plate,path=None,color='cornflowerblue'):
    '''
    Plot the number of samples per each person.
    Mandatory inputs:
     - f_df, df containing count of samples per each plate, per each subjectID.
     - plate, plate to generate plot for
    Optional inputs:
    - path, location to save fig
    '''
    data = [f_df.s_Sample,f_df[f_df.plateName==plate]['s_Sample']]
    colors = ['lightgray',color]
    most = max(f_df.s_Sample)
    fig, ax = plt.subplots(tight_layout=True)
    ax.hist(data,color=colors,label=['all plates',plate],density=True,align='left',bins=most)
    ax.set_title(plate)
    ax.set_xlabel('Samples per person on plate')
    ax.set_ylabel('Density')
    ax.legend()

    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)

def plot_samples_per_person(df,folder=None):
    '''
    Generates plots for each plate of the distribution of number of samples per person on plate.
    Mandatory input:
        - df, standard df
    Optional input:
        - path to folder to save figs in.
    '''
    freq = df[['s_Sample','plateName','subjectID']].drop_duplicates().groupby(by=['plateName','subjectID']).count().reset_index()
    if 'wellR1' not in df.columns:
        for plate in freq.plateName.unique():
            if folder:
                path = folder + 'SamplesPerPerson_' + plate + '.pdf'
            else:
                path = None
            plot_number_samples(freq,plate,path=path)
    else:
        for plate in freq.plateName.unique():
            if df[df.plateName==plate]['wellR1'].isna().values[0]:
                if folder:
                    path = folder + 'SamplesPerPerson_' + plate + '.pdf'
                else:
                    path = None
                plot_number_samples(freq,plate,path=path)



def find_mismatched_replicates(df):
    '''
    Returns plates that do not have the same replicate layout. This typically
    occurs because both sample replicates are on the same plate.
    
    Mandatory input:
        df = dataset, per usual
    '''
    if 'wellR1' in df.columns:
        mismatched = df[(df.wellR1.notna())&(df.col_type=='sample') & (df.wellR1!=df.wellR2)]['plateName'].unique()
    else:
        mismatched = []
    return mismatched

def run_adjacentContamination(df,folder=None, show = False):
    '''
    Plots distribution of shared haplotypes across all samples for each plate. If plate, especially for
    adjacent wells, have higher distribution of shared haplotypes than dataset, likely a sign of plate
    contamination. Also identifies any plates in which samples from the same person are adjacent.
    
    if show = True, will display the wells for plates that have samples from the same person adjacent.
    
    Mandatory input:
        df = dataset, per usual
    Optional input:
        folder = place to save figs
        show = True or False
    '''
    plateMapper = getPlateMapper(df)
    around = getAroundMapper()
    sharedHaps, sharedKey, plateKey = get_shared(df,around,plateMapper)
    
    noCompare = find_mismatched_replicates(df)
    
    for plate in df['plateName'].unique():
        if plate not in noCompare:
            if folder:
                path = folder + 'sharedHaps_' + plate + '.pdf'
            else:
                path = None
            plot_shared(sharedHaps,sharedKey,plateKey,plate,plateMapper,path=path)
        else:
            print(plate + ' contains both replicates')
            
    plot_samples_per_person(df[~df.plateName.isin(noCompare)],folder=folder)

    adj_people = get_adj_people(df[~df.plateName.isin(noCompare)],around)
    if adj_people is not None:
        poor_layout = adj_people[adj_people.n_samePerson>0]
        adj_plates = poor_layout['plate'].unique()

        if poor_layout.size>0:
            print('Plates containing adjacent people:')
            for plate in adj_plates:
                print(plate)
            if show==True:
                with pd.option_context('display.max_rows', len(poor_layout)):
                   display(poor_layout)
        else:
            print('No tested plates have wells with the samples from the same person adjacent.')
        
## Identifying suspect plate & haplotype pair functions

def count_plate_haplotype_pairs(df):
    '''
    Returns counts, expected counts, maximum read count for each hapotype on each replicate plate.
    
    Mandatory input:
        df = dataset, as usual
    '''
    df = df.copy()
    df.loc[:,'R1_clusterSupport'] = np.where(df.loc[:,'R1_ReadCnt']>0,1,0)
    df.loc[:,'R2_clusterSupport'] = np.where(df.loc[:,'R2_ReadCnt']>0,1,0)
    by_plateA = pd.DataFrame({'countA' : df.loc[df.R1_clusterSupport==1,:].groupby( by=[ "plateName", "h_popUID"] ).size()}).reset_index()
    by_plateB = pd.DataFrame({'countB' : df.loc[df.R2_clusterSupport==1,:].groupby( by=[ "plateName", "h_popUID"] ).size()}).reset_index()
    by_plate_both = pd.DataFrame({'count' : df.loc[(df.R1_clusterSupport==1)&(df.R2_clusterSupport==1),:].groupby( by=[ "plateName", "h_popUID"] ).size()}).reset_index()

    by_plate = by_plateA.merge(by_plateB, on=['plateName','h_popUID'])
    medianHaps = pd.DataFrame({'expectedSamples' : by_plate_both.groupby('h_popUID')['count'].median()}).reset_index()
    maxCntA = pd.DataFrame({'maxReadCntA' : df.groupby(by=['plateName','h_popUID']).R1_ReadCnt.max()}).reset_index()
    maxCntB = pd.DataFrame({'maxReadCntB' : df.groupby(by=['plateName','h_popUID']).R2_ReadCnt.max()}).reset_index()
    merged = maxCntA.merge(maxCntB,on=['plateName','h_popUID']).merge(by_plate, on=['plateName','h_popUID']).merge(medianHaps,on='h_popUID')
    for tag in ['A','B']:
        merged['scaled' + tag] = merged['count' + tag]/merged['expectedSamples']
    
    return merged

def plot_plate_haplotype_pairs(count_df, threshold=2.5, ncols=4, path=None):
    '''
    For each plate, plots the difference in observed over expected haplotypes counts by the maximum read count of that haplotype on the plate. 
    Returns suspect haplotype plate pairs that are above a threshod for observed haplotypes per plate above expectation.
    Mandatory input:
    - count_df, df containing counts, expected counts, & maximum read counts for each haplotype on each replicate plate
    Optional input:
    - threshold, flag haplos where observed on plaate is 2.5x greater than expected
    - ncols, ncols to split figure into
    - path, path to save figure
    '''
    dfs = []
    onerow = False
    
    plates = count_df.plateName.unique()
    n = len(plates)
    if n <= ncols:
        ncols = n
        nrows = 1
        onerow=True
    else:
        nrows = int(np.ceil(n/ncols))
    
    plt.rcParams["axes.prop_cycle"] = plt.cycler("color", plt.cm.rainbow(np.flip(np.linspace(0,1,2))))
    fig,ax = plt.subplots(nrows=nrows,ncols=ncols,tight_layout=True,figsize=(4*ncols,4*nrows),sharey=True)
    
    for i, plate in enumerate(plates):
        row = int(np.floor(i/ncols))
        col = i % ncols
        
        if onerow==True:
            loc = col
            #ax[loc].set_xlabel('log10(Max Read Count of Hap in Sample)')
        else:
            loc = (row,col)
            
        for tag in ['A','B']:
            filt = count_df.loc[(count_df.plateName==plate),:].sort_values(by='maxReadCnt' + tag)
            ax[loc].plot(np.log10(filt['maxReadCnt'+tag]),filt['scaled'+tag],label=tag,alpha=0.3)
            ax[loc].scatter(np.log10(filt['maxReadCnt'+tag]),filt['scaled'+tag],alpha=0.3)
           
        suspects = filt.loc[(filt['scaledA'] > threshold)|(filt['scaledB']>threshold),:].reset_index(drop=True)
        dfs.append(suspects)
        
        for j in range(len(suspects)):
            for tag in ['A','B']:
                ax[loc].text(np.log10(suspects['maxReadCnt'+tag][j]),suspects['scaled'+tag][j]+0.1,suspects.h_popUID[j],fontsize=8,c='k',rotation=45)
        ax[loc].legend()
        ax[loc].set_title(plate)
        ax[loc].set_xlabel('log10(Max Read Count of Hap in Sample)')
        ax[loc].set_ylabel('Observed/Expected Samples w/ Hap')
    
    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)

    suspected = pd.concat(dfs)  
    suspected.reset_index(drop=True,inplace=True)
    
    return suspected


def get_suspected_toPlot(suspect,df):
    '''
    Returns haplotype df for suspect haplotype-plate pairs with well position available.
    Mandatory inputs:
    - suspect, df containing suspected plate-haplo pairs
    - df, standard df
    '''
    with_position = []
    for plate in suspect.plateName.unique():
        if 'wellR1' in df.columns:
            if df[df.plateName==plate]['wellR1'].notna().values[0]:
                with_position.append(plate)
    
    suspect_position = suspect[suspect.plateName.isin(with_position)]
    ## Here filter haps df to just the haplotype-plate pairs that are suspect
    filts = [df.loc[(df.plateName==plate)&(df.h_popUID==hap),:] for plate,hap in zip(suspect_position.plateName, suspect_position.h_popUID)]
    if len(filts):
        filt = pd.concat(filts)
        return filt
    
def plot_pie(x, ax, haplos,cdict,r,tag,fcols,frows):
    '''
    Plots pie charts.
    '''
    colored = [cdict[hap] for hap in haplos if pd.notna(x[hap])]
    sizes = [(np.log10(x[hap])) for hap in haplos if pd.notna(x[hap])]
    ax.pie(sizes, radius=r,colors=colored,center=(fcols[x['col_r'+tag]],frows[x['row_r'+tag]]))
    
    
def plot_suspected_plates(df,path=None): 
    '''
    Plots sample layout by plate of each suspect haplotype - plate pair.
    Mandatory input:
    - df, haplotpye df filtered to suspect plate-haplo pairs
    Optional input:
    - path, path to save fig.
    
    '''
    df['row_r1'] = df['wellR1'].str[0]
    df['col_r1'] = df['wellR1'].str[1:]
    df['row_r2'] = df['wellR2'].str[0]
    df['col_r2'] = df['wellR2'].str[1:]
    
    plates = df['plateName'].unique()
    
    row = ['H','G','F','E','D','C','B','A']
    col = ['1','2','3','4','5','6','7','8','9','10','11','12']
    rows = np.repeat(row,len(col))
    cols = np.tile(col,len(row))
    
    all_haplos = np.sort(df.h_popUID.unique())
    colors = plt.cm.rainbow(np.flip(np.linspace(0,1,len(all_haplos))))
    cdict = dict(zip(all_haplos,colors))
    fcols = dict(zip(col,range(len(col))))
    frows = dict(zip(row,range(len(row))))
    
    nPlates = len(plates)

    fig,ax=plt.subplots(nrows=nPlates,ncols=2,tight_layout=True,figsize=(9,3*nPlates))
    for i, plate in enumerate(plates):
        if nPlates > 1:
            locA = (i,0)
            locB = (i,1)
        else:
            locA = 0
            locB = 1

        # Plot background grey circles
        colsF = [fcols[i] for i in cols]
        rowsF = [frows[i] for i in rows]
        ax[locA].scatter(colsF,rowsF,c='grey')
        ax[locB].scatter(colsF,rowsF,c='grey')
        y_init = ax[locA].get_ylim()
        x_init = ax[locA].get_xlim()

        filt = df.loc[df.plateName==plate,:]
        haplos = filt.h_popUID.unique()

        # Circle the sample in that plate with the maximum read count for that haplotype
        for hap in haplos:
            filtHaps = filt.loc[filt.h_popUID==hap,:].reset_index()
            ixA = filtHaps.R1_ReadCnt.idxmax()
            ixB = filtHaps.R2_ReadCnt.idxmax()
            if pd.notna(filtHaps.col_r1[ixA]):
                ax[locA].scatter(fcols[filtHaps.col_r1[ixA]],frows[filtHaps.row_r1[ixA]],s=200,facecolors='none',edgecolors=cdict[hap])
            if pd.notna(filtHaps.col_r2[ixB]):
                ax[locB].scatter(fcols[filtHaps.col_r2[ixB]],frows[filtHaps.row_r2[ixB]],s=200,facecolors='none',edgecolors=cdict[hap],label=hap)

        # Plote pie charts for each sample containing a suspicious haplotype.
        filtA = filt.dropna(subset=['col_r1','row_r1'])
        filtB = filt.dropna(subset=['col_r2','row_r2'])
        dfA = filtA.pivot(index = ['s_Sample','col_r1','row_r1'],columns=['h_popUID'], values='R1_ReadCnt').rename_axis(None,axis=1).reset_index()
        dfB = filtB.pivot(index = ['s_Sample','col_r2','row_r2'],columns=['h_popUID'], values='R2_ReadCnt').rename_axis(None,axis=1).reset_index()
        dfA.apply(lambda x : plot_pie(x,ax[locA],haplos=haplos,cdict=cdict,r=0.3,tag='1',fcols=fcols,frows=frows),axis=1)
        dfB.apply(lambda x : plot_pie(x,ax[locB],haplos=haplos,cdict=cdict,r=0.3,tag='2',fcols=fcols,frows=frows),axis=1)
        ax[locA].set_ylim(y_init)
        ax[locA].set_xlim(x_init)
        ax[locB].set_ylim(y_init)
        ax[locB].set_xlim(x_init)

        # Add subjectID labels
        for j in filtA.index:
            ax[locA].annotate(filtA.subjectID[j],(fcols[filtA.col_r1[j]],frows[filtA.row_r1[j]]), fontsize=7,c='k',horizontalalignment='center', verticalalignment='bottom',xytext=(0,5),textcoords='offset points')
        for k in filtB.index:
            ax[locB].annotate(filtB.subjectID[k],(fcols[filtB.col_r2[k]],frows[filtB.row_r2[k]]),fontsize=7,c='k',horizontalalignment='center', verticalalignment='bottom',xytext=(0,5),textcoords='offset points')


        ax[locA].set_title(plate + '_repA')
        ax[locB].set_title(plate + '_repB')

        ax[locA].yaxis.set_ticks(range(0, 8, 1),row)
        ax[locB].yaxis.set_ticks(range(0, 8, 1),row)
        ax[locA].xaxis.set_ticks(range(0, 12, 1),col)
        ax[locB].xaxis.set_ticks(range(0, 12, 1),col)
        ax[locA].set_frame_on(True)
        ax[locB].set_frame_on(True)
        ax[locB].legend(bbox_to_anchor=(1.02,0.75))
        
    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)
    
def run_flagHaplotypePlatePairs(df,threshold=2.5,ncols=4,folder=None):
    '''
    Plots & identifies any haplotypes that are overrepresented on a plate.
    If well-position info available, plots location of flagged haplos on each replicate plate.
    Mandatory inputs:
    - df, standard df
    Optional inputs:
    - threshold, flag haplos where observed on plaate is 2.5x greater than expected
    - ncols, ncols to split figure into
    - fodler = folder in which to save figures
    '''
    
    mismatched = find_mismatched_replicates(df)
    
    for plate in mismatched:
        print(plate + ' contains both replicates.')
        
    counts = count_plate_haplotype_pairs(df[~df.plateName.isin(mismatched)])
    
    if folder:
        path1 = folder + 'HaploCounts_maxReadCnt_plate.pdf'
        path2 = folder + 'suspectHaploPlatePairs.pdf'
    else:
        path1 = None
        path2 = None
        
    suspect = plot_plate_haplotype_pairs(counts, threshold=threshold, ncols=ncols, path=path1)
    
    suspect_df = get_suspected_toPlot(suspect,df)
    
    if suspect_df is not None:
        plot_suspected_plates(suspect_df,path2)
        
        
## Check sample quality

def aggregate_to_sample(df):
    '''
    Returns data frame with read count metrics by sample rather than by haplotype.
    Mandatory inputs:
        - df, the dataset per usual
    '''
    if 'quant_varATS' in df.columns:
        by_sample = df[['s_Sample','s_ReadCntTotUsed','s_ReadCntTotUsedPercent','s_FinalClusterCnt','quant_varATS','col_type','plateName','expt','subjectID','date']].drop_duplicates(ignore_index=True)
        by_sample['log_quant_varATS'] = np.log10(by_sample['quant_varATS'])
        
    else:
        by_sample = df[['s_Sample','s_ReadCntTotUsed','s_ReadCntTotUsedPercent','s_FinalClusterCnt','col_type','plateName','expt','subjectID','date']].drop_duplicates(ignore_index=True)
    by_sample['s_TotReads'] = (by_sample['s_ReadCntTotUsed']*100)/by_sample['s_ReadCntTotUsedPercent']
    chimeras = df[['s_Sample','c_ChiReadCnt','c_ChiClusCnt']].groupby(by='s_Sample').sum()
    by_sample = by_sample.merge(chimeras,on='s_Sample')
    by_sample.replace([np.inf, -np.inf], np.nan, inplace=True)
    
    return by_sample

def plot_distribution(df, var,c = None,label = None,log=False,path=None):
    '''
    Plots histogram.
    Mandatory inputs:
        - df, dataset must have column `col_type`
        - var, variable to plot
    Optional inputs:
        - label, x-axis label
        - log, should variable be plotted on log10 scale
        - path, location to save figure.
    '''
    if var in df.columns:
        if not label:
            label = var

        data = df[(df[var].notna()) &(df.col_type=='sample')].copy()

        if log:
            data[var] = np.log10(data[var])

        fig,ax = plt.subplots(tight_layout=True)
        if c:
            values = data[c].unique()
            colors = plt.cm.rainbow(np.flip(np.linspace(0,1,len(values))))
            dati = [data.loc[data[c]==value,var] for value in values]
            ax.hist(dati,bins=25,color=colors,stacked=True,label=values)
            ax.legend()
        else:
            ax.hist(data[var],bins=25,color='cornflowerblue')
        ax.set_xlabel(label)
        ax.set_ylabel('Count')
        if path:
            fig.savefig(path,bbox_inches='tight',dpi=300)
        

def plot_scatter(df,x,y,c=None,labelX=None,labelY=None,labelC=None,folder=None,log=[],colormap = 'viridis', color='cornflowerblue'):
    '''
    Scatter plots.
    Mandatory input:
        - df, dataset to plot
        - x, variable on x axis
        - y, variable on y axis
    Optional inputs:
        - c, variable to color by
        - labelX, label for x
        - labelY, label for y
        - labelC, label for color variable
        - folder, directory to save figure
        - log, [] or list of integers. integer refers to which variable should be on log scale {x:1,y:2,c:3}.
        - colormap, colormap to use.
        - if no variable to color by, color to use for plot.
    '''
    if not labelX:
        labelX = x
    if not labelY:
        labelY = y
    
    subset = df[(df[x].notna()) & (df[y].notna())].copy()
    
    if c:
        if not labelC:
            labelC = c
        #subset = df[(df[x].notna()) & (df[y].notna()) & (df[c].notna())].copy()
        C = subset[c]
    else:
        #subset = df[(df[x].notna()) & (df[y].notna())].copy()
        C = color
    

    
    plt.set_cmap(colormap)
    fig, ax = plt.subplots(tight_layout=True)
    if len(log):
        for i in log:
            if i == 1:
                ax.set_xscale('log')
            if i == 2:
                ax.set_yscale('log')
            if i == 3:
                C = np.log10(C)
    
    
    ax.set_xlabel(labelX)
    ax.set_ylabel(labelY)
    if c:
        if np.issubdtype(df[c].dtype, np.number):
            scat = ax.scatter(x=subset[x], y=subset[y],alpha=0.3,c=C)
            cbar = plt.colorbar(scat,label=labelC)
            cbar.solids.set(alpha=1)
        else:
            values = subset[c].unique()
            colors = plt.cm.rainbow(np.flip(np.linspace(0,1,len(values))))
            for color, value in zip(colors,values):
                xs = subset.loc[subset[c]==value,x]
                ys = subset.loc[subset[c]==value,y]
                ax.scatter(xs,ys,color=color,alpha=0.3,label=value)
            ax.legend(bbox_to_anchor=(1,1))
    else:
        scat = ax.scatter(x=subset[x], y=subset[y],alpha=0.3,c=C)
    
    if folder:
        if c:
            path = folder + x + '_' + y + '_' + c + '.pdf'
        else:
            path = folder + x + '_' + y + '.pdf'
        fig.savefig(path,bbox_inches='tight',dpi=300)
        
        
def run_checkSamples(df,folder=None):
    '''
    Generates plots to look for samples with a low % of useable reads, low number of useable reads, poor amplification, and high chimeras.
    Mandatory inputs:
        - df, the old dataset
    Optional inputs:
        - folder, path to folder in which to save figs.
    '''
    # Aggregate to sample level
    sampled = aggregate_to_sample(df)
    
    variables = ['s_TotReads','s_ReadCntTotUsed','s_ReadCntTotUsedPercent','s_FinalClusterCnt','log_quant_varATS','c_ChiReadCnt']
    labels = ['Total reads','Total reads used','% of reads used','# of haplotypes per sample', 'log10(qpcr)','Chimeric reads']
    
    variablesC = [var for var in variables if var in sampled.columns]
    
    # Plot histograms
    for lab, var in zip(labels,variables):
        if var == 'quant_varATS':
            log = True
        else:
            log = False
        if folder:
            path = folder + var + '_bySample.pdf'
        else:
            path = None
        plot_distribution(sampled, var,c='expt',label=lab,log=log,path=path)
    
    # Check correlations
    print('Correlation matrix:')
    display(sampled[variablesC].corr())
    
    # Plot scatterplots
    
    # What is associated with useable percentage of reads
    plot_scatter(sampled,variables[0],variables[2],c=variables[5],labelX=labels[0],labelY=labels[2],labelC=labels[5],folder=folder,colormap = 'cividis_r')
    if variables[4] in sampled.columns:
        plot_scatter(sampled,variables[4],variables[2],c='plateName',labelX=labels[4],labelY=labels[2],labelC='Plate',folder=folder)
    if variables[4] in sampled.columns:
        plot_scatter(sampled,variables[4],variables[2],c='expt',labelX=labels[4],labelY=labels[2],labelC='Experiment',folder=folder)
    
    # What is associated with useable number of reads?
    if variables[4] in sampled.columns:
        plot_scatter(sampled,variables[4],variables[1],c='plateName',labelX=labels[4],labelY=labels[1],labelC='Plate',folder=folder)
    if variables[4] in sampled.columns:
        plot_scatter(sampled,variables[4],variables[1],c='expt',labelX=labels[4],labelY=labels[1],labelC='Experiment',folder=folder)
    
    # How was the amplification?
    if variables[4] in sampled.columns:
        plot_scatter(sampled,variables[0],variables[4],c='expt',labelX=labels[0],labelY=labels[4],labelC='Experiment',folder=folder)
    
    # Are chimeric reads associated with qPCR value?
    if variables[4] in sampled.columns:
        plot_scatter(sampled,variables[4],variables[5],c=variables[0],labelY='log10(Chimeric Reads)',labelX=labels[4],labelC=labels[0],log=[2],folder=folder,colormap = 'viridis')
    
    # What impacts the number of haplotypes detected?
    plot_scatter(sampled,variables[0],variables[3],c='expt',labelY=labels[3],labelX=labels[0],labelC='Experiment',folder=folder)
    plot_scatter(sampled,variables[1],variables[3],c='expt',labelY=labels[3],labelX=labels[1],labelC='Experiment',folder=folder)
    plot_scatter(sampled,variables[2],variables[3],c='expt',labelY=labels[3],labelX=labels[2],labelC='Experiment',folder=folder)
    if variables[4] in sampled.columns:
        plot_scatter(sampled,variables[4],variables[3],c=variables[2],labelY=labels[3],labelX=labels[4],labelC=labels[2],folder=folder,colormap = 'viridis')
    plot_scatter(sampled,variables[5],variables[3],c='expt',labelY=labels[3],labelX=labels[5],labelC='Experiment',folder=folder,colormap = 'viridis')
    
## Filter & flag
##
def add_minimums(df):
    '''
    Adds minimum frequency, frequency difference between replicates and minimum haplotype read depth.
    '''
    for rep in ['R1_','R2_']:
        df[rep+'MapFrac'] = np.where(df[rep+'MapFrac'].isna(),0.0001,df[rep+'MapFrac'])
        df[rep+'ReadCnt'] = np.where(df[rep+'ReadCnt'].isna(),0.1,df[rep+'ReadCnt'])
        
    df['freqDiff'] = np.absolute(df.R1_MapFrac - df.R2_MapFrac)
    df['minFreq'] = np.minimum(df.R1_MapFrac,df.R2_MapFrac)
    df['minReadCnt'] = np.minimum(df.R1_ReadCnt,df.R2_ReadCnt)
    return df

def run_filterOptions(df,folder=None):
    '''
    Generates plots to identify haplotype read depths or minimum frequency thresholds on which to filter.
    Mandatory inputs:
        - df, the old dataset
    Optional inputs:
        - folder, path to folder in which to save figs.
    '''
    
    df = add_minimums(df)
    
    if 'quant_varATS' in df.columns:
        plot_scatter(df, 'quant_varATS', 'minFreq',c='freqDiff',labelX='qPCR',labelY='Minimum frequency',labelC='Differnece in haplotype frequency across replicates',folder=folder,log=[1,2])
        plot_scatter(df, 'quant_varATS', 'minReadCnt',c='freqDiff',labelX='qPCR',labelY='Minimum read depth per haplotype',labelC='Difference in haplotype frequency across replicates',folder=folder,log=[1,2])

    plot_scatter(df, 'freqDiff', 'minFreq',c='expt',labelX='Difference in haplotype frequency across replicates',labelY='Minimum frequency',labelC='Experiment',folder=folder,log=[2])
    plot_scatter(df, 'freqDiff', 'minReadCnt',c='expt',labelX='Difference in haplotype frequency across replicates',labelY='Minimum read depth per haplotype',labelC='Experiment',folder=folder,log=[2])
        
## Filter
def flag_samples(df,expr,flag):
    '''
    Flags haplotypes in df that match boolean expression. 
    
    Mandatory inputs:
        - df, the dataset per usual
        - expr, boolean expression selecting rows in df. Expression looks like 'plateName == `GEORGE`' 
        See pandas.query for help: https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.query.html
        - flag, str to add to flag column
    '''
    new_df = df.copy()
    if 'flag' not in df.columns:
        new_df['flag'] = ''
    new_df.loc[new_df.query(expr).index, 'flag'] = new_df.query(expr)['flag'].apply(lambda x: flag if (x=='')|(pd.isnull(x)) else x + '; ' + flag)

    return new_df

def filter_samples(df, expr):
    '''
    Filters out haplotypes that match boolean expression.
    
    Mandatory inputs:
    - df, the dataset per usual
    - expr, boolean expression selecting rows in df. Expression looks like 'plateName == `GEORGE`'
    See pandas.query for help: https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.query.html
    '''
    new_df = df.query(expr)
    
    return new_df


def run_flags(df,flags):
    '''
    Add all flags to dataset.
    Mandatory inputs:
        - df, dataset
        - flags, dictionary with {expr:flag}
          For expression formatting see, pandas.query
    '''
    if 'freqDiff' not in df.columns:
        df = add_minimums(df)
    
    for expr,flag in flags.items():
        df = flag_samples(df,expr,flag)
        
    return df

def run_filters(df,filters):
    '''
    Filter out all data.
        Mandatory inputs:
        - df, dataset
        - filters, list of boolean expressions on which to filter.
          For expression formatting see, pandas.query
    '''
    if 'freqDiff' not in df.columns:
        df = add_minimums(df)
    
    for expr in filters:
        df = filter_samples(df,expr)
        
    return df

## Summarise

def plot_reads_used_per_sample(df,c='cornflowerblue',path=None):
    '''
    Plots distribution of reads used per sample.
    Mandatory inputs:
        - df
    optional:
        - c = color for plot can be hexcode or named mpl color.
        - path = path to save fig at.
    '''
    bySample = df.groupby('s_Sample')['c_ReadCnt'].sum()

    fig,ax = plt.subplots()
    ax.hist(bySample,align='mid',ec='white',bins=20,color=c)
    ax.set_xlabel('Reads used per sample')
    ax.set_ylabel('Count')
    ax.text(.05, .99, 'Median: ' + str(int(np.median(bySample))),fontsize=14, ha='left', va='top', transform=ax.transAxes)
    ax.text(.05,.92,'Average: ' + str(np.round(np.average(bySample),1)),fontsize=14, ha='left', va='top', transform=ax.transAxes)
    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)

def plot_reads_per_haplo(df,path=None,c='cornflowerblue'):
    '''
    Plots distribution of read depth per haplotype
    Mandatory inputs:
        - df
    optional:
        - c = color for plot can be hexcode or named mpl color.
        - path = path to save fig at.
    '''
    fig,ax = plt.subplots()
    ax.hist(df.c_ReadCnt,align='mid',ec='white',bins=np.arange(0,100000,1000),color=c)
    ax.set_xlabel('Read depth per haplotype')
    ax.set_ylabel('Count')
    ax.text(.95, .99,'Median: ' + str(int(np.median(df.c_ReadCnt))),fontsize=14, ha='right', va='top', transform=ax.transAxes)
    ax.text(.95,.92,'Average: ' + str(np.round(np.average(df.c_ReadCnt),1)),fontsize=14, ha='right', va='top', transform=ax.transAxes)
    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)
        
def plot_samples_per_haplo(df,path=None,c='cornflowerblue'): 
    '''
    Plots distribution of number of samples a haplotype is in.
    Mandatory inputs:
        - df
    optional:
        - c = color for plot can be hexcode or named mpl color.
        - path = path to save fig at.
    '''
    haps_sample = pd.DataFrame({'nSample' : df.groupby('h_popUID').size()}).reset_index()
    fig,ax = plt.subplots()
    ax.hist(haps_sample.nSample, align='left',ec='white', bins=np.logspace(np.log10(min(haps_sample.nSample)),np.log10(max(haps_sample.nSample)), 50),color=c) #bins=np.arange(1,max(haps_sample.nSample)+1)
    ax.set_xscale('log')
    ax.set_xlabel('Number of samples with haplotype')
    ax.set_ylabel('Number of haplotypes')
    ax.text(.95, .99,'Median: ' + str(np.median(haps_sample.nSample)),fontsize=14, ha='right', va='top', transform=ax.transAxes)
    ax.text(.95,.92,'Average: ' + str(np.round(np.average(haps_sample.nSample),1)),fontsize=14, ha='right', va='top', transform=ax.transAxes)
    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)

def plot_haplos_per_sample(df,path=None,c='cornflowerblue'):
    '''
    Plots distribution of nubmer of haplotypes per sample.
    Mandatory inputs:
        - df
    optional:
        - c = color for plot can be hexcode or named mpl color.
        - path = path to save fig at.
    '''
    samples_hap = pd.DataFrame({'nHaps' : df.groupby('s_Sample').size()}).reset_index()
    fig,ax = plt.subplots()
    values, counts=np.unique(samples_hap.nHaps,return_counts=True)
    ax.bar(values,counts,align='center',ec='white',color=c)
    ax.set_xlabel('Number of Haplotypes in Sample')
    ax.set_ylabel('Number of Samples')
    ax.set_yscale('log')
    ax.text(.95, .99,'Median: ' + str(np.median(samples_hap.nHaps)),fontsize=14, ha='right', va='top', transform=ax.transAxes)
    ax.text(.95, .92,'Average: ' + str(np.round(np.average(samples_hap.nHaps),1)),fontsize=14, ha='right', va='top', transform=ax.transAxes)
    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)
        
def plot_pop_haplo_freq(df,path=None,c='cornflowerblue'):
    '''
    Plots population frequency for each haplotype.
    Mandatory inputs:
        - df
    optional:
        - c = color for plot can be hexcode or named mpl color.
        - path = path to save fig at.
    '''
    dfnew = df.copy()
    totalReads = np.sum(dfnew['c_ReadCnt'])
    dfnew['hapPopFreq'] = dfnew.groupby('h_popUID')['c_ReadCnt'].transform('sum')/totalReads
    filt = dfnew.loc[:,('h_popUID','hapPopFreq')].drop_duplicates()
    
    fig,ax = plt.subplots()
    ax.hist(filt.hapPopFreq,ec='white',bins=np.arange(0,0.105,0.005),align='mid',color=c)
    ax.set_xlabel('Haplotype frequency in population by reads')
    ax.set_ylabel('Count')
    ax.text(.95, .99,'Median: ' + str(np.round(np.median(filt.hapPopFreq),4)),fontsize=14, ha='right', va='top', transform=ax.transAxes)
    ax.text(.95, .92,'Average: ' + str(np.round(np.average(filt.hapPopFreq),4)),fontsize=14, ha='right', va='top', transform=ax.transAxes)
    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)
        
def plot_sample_haplo_freq(df,path=None,c='cornflowerblue'):
    '''
    Plots distribution of within-sample freq for haplotypes.
    Mandatory inputs:
        - df
    optional:
        - c = color for plot can be hexcode or named mpl color.
        - path = path to save fig at.
    '''
    dfnew = df.copy()
    dfnew['ReadTotal'] = dfnew.groupby('s_Sample')['c_ReadCnt'].transform(np.sum)
    dfnew['adj_ReadFrac'] = dfnew['c_ReadCnt']/dfnew['ReadTotal']
    
    fig,ax = plt.subplots()
    ax.hist(dfnew.adj_ReadFrac,bins=np.arange(0,1.05,0.05),align='mid',ec='white',color=c)
    ax.set_xlabel('Haplotype frequency in sample')
    ax.set_ylabel('Count')
    ax.text(.95, .99,'Median: ' + str(np.round(np.median(dfnew.c_ReadFrac),2)),fontsize=14, ha='right', va='top', transform=ax.transAxes)
    ax.text(.95,.92,'Average: ' + str(np.round(np.average(dfnew.c_ReadFrac),2)),fontsize=14, ha='right', va='top', transform=ax.transAxes)
    if path:
        fig.savefig(path,bbox_inches='tight',dpi=300)


def run_summary(df, c='cornflowerblue', folder=None):
    '''
    Generates figures summarizing haplotypes in dataset.
    Mandatory inputs:
        - df
    optional:
        - c = color for plots can be hexcode or named mpl color.
        - folder, path to folder in which to save plots.
    '''
    if folder:
        path1 = folder + 'reads_used_per_sample.pdf'
        path2 = folder + 'reads_per_haplo.pdf'
        path3 = folder + 'samples_per_haplo.pdf'
        path4 = folder + 'haplos_per_sample.pdf'
        path5 = folder + 'pop_haplo_freq.pdf'
        path6 = folder + 'sample_haplo_freq.pdf'
    else:
        path1 = None
        path2 = None
        path3 = None
        path4 = None
        path5 = None
        path6 = None
        
    plot_reads_used_per_sample(df,path=path1,c=c)
    plot_reads_per_haplo(df,path=path2,c=c)
    plot_samples_per_haplo(df,path=path3,c=c)
    plot_haplos_per_sample(df,path=path4,c=c)
    plot_pop_haplo_freq(df,path=path5,c=c)
    plot_sample_haplo_freq(df,path=path6,c=c)
        
