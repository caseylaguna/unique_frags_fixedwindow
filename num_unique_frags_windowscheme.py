#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Feb  7 11:10:06 2025

@author: caseylaguna
"""


import numpy as np
import csv
import os
import matplotlib.pyplot as plt
import tqdm
import seaborn

### library Functions (from Jmod)


def frag_to_peak(frag_dict,return_frags=False):
    peaks = np.array(list(frag_dict.values()))
    order = np.argsort(peaks[:,0])
    if return_frags:
        ordered_frags = np.array(list(frag_dict.keys()))[order]
        return peaks[order],ordered_frags
    else:
        return peaks[order]


def load_tsv_speclib(spec_lib_file):
    # load speclib files from DIA-NN
    print("using: load_tsv_speclib")
    with open(spec_lib_file,newline="") as tsv_file:
        csv_reader = csv.DictReader(tsv_file,delimiter="\t")
        all_columns  = csv_reader.fieldnames
        python_lib = {}
        idx = 0
        for row in csv_reader:
            row["ModifiedPeptide"] = row["ModifiedPeptide"].strip("_")
            unique_id = (row["ModifiedPeptide"],float(row["PrecursorCharge"]))
            python_lib.setdefault(unique_id,{})
            python_lib[unique_id]["mod_seq"] = row["ModifiedPeptide"]
           # print(python_lib)
            
            
            if "StrippedPeptide" in row:
                python_lib[unique_id]["seq"] = row["StrippedPeptide"]
            #    print(python_lib)
                
            else:
                python_lib[unique_id]["seq"] = row["PeptideSequence"]
             #   print(python_lib)
                
            python_lib[unique_id]["prec_mz"] = float(row["PrecursorMz"])
            python_lib[unique_id]["prec_z"] = float(row["PrecursorCharge"]) 
            
            #print(python_lib)
            
            if "RT" in row:
                rt = row["RT"]
            elif "Tr_recalibrated" in row:
                rt = row["Tr_recalibrated"]
            elif "iRT" in row:
                rt = row["iRT"]
            else:
                raise ValueError("Unknown retention time column")
            #print(python_lib)
            
            python_lib[unique_id]["iRT"] = None if rt=="" else float(rt)
            python_lib[unique_id].setdefault("frags",{})
            loss=""
            if "FragmentLossType" in row:
                loss = str(row["FragmentLossType"])
                if loss in ["unknown","noloss"]:
                    loss=""
                else:
                    loss = "-"+loss
                    
            if "FragmentNumber" in row:
                frag_type = str(row["FragmentType"])+str(row["FragmentNumber"])+loss+"_"+str(row["FragmentCharge"])
            else:
                frag_type = str(row["FragmentType"])+str(row["FragmentSeriesNumber"])+loss+"_"+str(row["FragmentCharge"])
            
            #print("Frag type is:" + frag_type)
            
            if "FragmentMz" in row:
                python_lib[unique_id]["frags"][frag_type]=[float(row["FragmentMz"]),float(row["RelativeIntensity"])]
            else:
                python_lib[unique_id]["frags"][frag_type]=[float(row["ProductMz"]),float(row["LibraryIntensity"])]
            if "IonMobility" in row:
                if row["IonMobility"]!="":
                    python_lib[unique_id]["IonMob"] = float(row["IonMobility"]) 
            
            #print(python_lib)
            
            ### Protein info
            if "ProteinGroup" in row:
                python_lib[unique_id]["protein_group"] = row["ProteinGroup"]
            if "ProteinName" in row:
                python_lib[unique_id]["protein_name"] = row["ProteinName"]
            elif "ProteinID" in row:
                python_lib[unique_id]["protein_name"] = row["ProteinID"]
            if "Genes" in row:
                python_lib[unique_id]["genes"] = row["Genes"]
           # print(python_lib)
            
         
        
            #idx+=1
            #if idx== 2:
            #    break
        
        for key in python_lib:
            python_lib[key]["spectrum"],python_lib[key]["ordered_frags"] = frag_to_peak(python_lib[key]["frags"],return_frags=True)
            # python_lib[key]["spec_frags"] = specific_frags(python_lib[key]["frags"]) # Note: does not work if only one frag in entry
        return python_lib
    
    
def find_shared_frags_separate(window_scheme):
    
#giant list of precusor's fragments similar fragment count
#each sublist is the current window
#sublist of that sublist is each peptide that falls into current window range
#each position inside that list represents a fragment, and the number there represents how many shared fragments that particular frag has to separate peptides with similar m/z and rt
    all_outputs = []
    for window_edges in window_scheme:
        #print(window_edges)
    
    #print(window_edges)
    
    #list of this windows precursors' shared peptides 
    #each sublist is a precursor that matches this window, and each list inside that list is that precursors fragments,
    #where position one is fragment one, and the numerical value present is number of shared fragments of similar peptides in this library
        all_shared_frags =[]
        for idx, (rt, mz) in enumerate(tqdm.tqdm(rt_mz1)):
        #print(rt, mz)
        #print(window_edges)
        #print(rt)
            window_bool = np.logical_or(np.logical_and(mz>window_edges[0][0], mz<window_edges[0][1]), np.logical_and(mz>window_edges[1][0], mz<window_edges[1][1]))
            
            num_window_matches = np.sum(window_bool)
            

        #if current mz doesnt match current window, move onto next m/z
            if num_window_matches==0:
                continue
        # error statement for if there is more than one window match
            assert num_window_matches==1
        
        #capture current window if the current m/z fits inside it
            window = window_edges
        #print("Matching window")
        #print(window)

        #find all other peptides with similar retention times
            close_prec = np.isclose(rt,rt_mz1[:,0], atol=rt_tol, rtol=0)
       
        #find all other peptides that fit inside this window
            window_prec = np.logical_or(np.logical_and(rt_mz1[:,1]>= window_edges[0][0], rt_mz1[:,1] <window_edges[0][1]), np.logical_and(rt_mz1[:,1]>window_edges[1][0], rt_mz1[:,1]<window_edges[1][1]))
        
        #capture peptides that are both inside current window, and similar in retention time
            prec_to_compare = np.where(np.logical_and(window_prec,close_prec))[0]
      
        #capture all fragments of similar peptides
            prec_frags = [lib_list[i] for i in prec_to_compare if i!=idx] #list of precursors with similar m/z and rt
       # print(prec_frags)
        
       #if there are similar peptides,
            if len(prec_frags)>0:
            
            #make a giant list of all the similar peptides' fragments
                all_frags = np.sort(np.concatenate(prec_frags)) #order all fragments
            
            #list of shared fragments for all fragments in current peptide
            #position one in this list is amount of shared fragements that fragment one in current peptide has
                shared_frags = []
            
            #iterate through our current peptides' fragements 
                for frag in lib_list[idx]:
                #print(frag)
                
                #count how many times current fragement in current peptide is seen duplicated on this list
                #add numerical "repeat count" to shared_frag list
                    shared_frags.append(np.sum(np.isclose(frag,all_frags,rtol=mz_rtol,atol=mz_atol))) #sum up fragments that are the same in this loop
           # print(shared_frags) #total shared frags for this PEPTIDE
            
            #
                all_shared_frags.append(shared_frags) #add this list to a bigger list to keep track of this windows peptides
            
            
            

        all_outputs.append(all_shared_frags) #add this list to bigger list to keep track of each window
    return all_outputs


def find_shared_frags_together(windowscheme):
    all_outputs = []
    for window_edges in windowscheme:
        all_shared_frags =[]
        for idx,(rt,mz) in enumerate(tqdm.tqdm(rt_mz1)):
        # break
        
        ## find which window it's in
            window_bool = np.logical_and(mz>=window_edges[:-1],mz<window_edges[1:])
            num_window_matches = np.sum(window_bool)
            if num_window_matches==0:
                continue
        # break
            assert num_window_matches==1
        
        # window = windows[window_bool][0]
            window = np.array([window_edges[:-1][window_bool][0],window_edges[1:][window_bool][0]])
        ## find which are close in RT
            close_prec = np.isclose(rt,rt_mz1[:,0],atol=rt_tol,rtol=0)
        
        ## find which are in the same window
            window_prec = np.logical_and(rt_mz1[:,1]>=window[0],rt_mz1[:,1]<window[1])
        
            prec_to_compare = np.where(np.logical_and(window_prec,close_prec))[0]
    
            prec_frags = [lib_list[i] for i in prec_to_compare if i!=idx]
            if len(prec_frags)>0:
                all_frags = np.sort(np.concatenate(prec_frags))
                shared_frags = []
                for frag in lib_list[idx]:
                    shared_frags.append(np.sum(np.isclose(frag,all_frags,rtol=mz_rtol,atol=mz_atol)))
                all_shared_frags.append(shared_frags)
        all_outputs.append(all_shared_frags)
    return all_outputs


## Load in library
library = load_tsv_speclib("DiannPlexHYE_LF.msp.tsv")


## set tolerances
mz_atol = .05
mz_rtol = 0#10e-6
rt_tol = 3


#capture_one_lowerlim = 350
#capture_one_upperlim = 625
#capture_two_upperlim = 900

capture_one_lowerlim = 400
capture_one_upperlim = 656
capture_two_upperlim = 912


splitwindowwidth = [4, 8, 16, 32]
togwindowwidth = [8, 16, 32, 64]

all_windows_split = []
all_windows_together = []

#getting list of windows for split graph
for i in range(len(splitwindowwidth)):
    
    combined_windows = []
    capture_one_windows = np.arange(capture_one_lowerlim, capture_one_upperlim, splitwindowwidth[i])
    capture_two_windows = np.arange(capture_one_windows[-1], capture_two_upperlim, splitwindowwidth[i])
  
    for j in range(len(capture_one_windows)):
        if j == len(capture_one_windows) - 1:
            break
        
        window1 = [capture_one_windows[j], capture_one_windows[j+1]]
        window2 = [capture_two_windows[j], capture_two_windows[j+1]]
        combined_windows.append([window1, window2])
    all_windows_split.append(combined_windows)
#play around to make sure 625 is captured

#getting list of windows for together graph
for i in range(len(togwindowwidth)):
    capture = np.arange(capture_one_lowerlim, capture_two_upperlim, togwindowwidth[i])
    all_windows_together.append(capture)
    
#plotting toghether graph
for i in range(len(all_windows_together)):
    plt.subplot(2, 2, i+1)
    plt.vlines(np.arange(len(all_windows_together[i])-1), all_windows_together[i][:-1],all_windows_together[i][1:])
plt.show()


#organzing and plotting split graph
all_bottom1 = []
all_bottom2 = []
all_top1 = []
all_top2 = []
for windowscheme in all_windows_split:
    bottom_of_lines1 = []
    top_of_lines1 = []
    
    bottom_of_lines2 = []
    top_of_lines2 = []
    
    for window in windowscheme:
        bottom_of_lines1.append(window[0][0])
        top_of_lines1.append(window[0][1])
        
        bottom_of_lines2.append(window[1][0])
        top_of_lines2.append(window[1][1])
    all_bottom1.append(bottom_of_lines1)
    all_top1.append(top_of_lines1)
    all_bottom2.append(bottom_of_lines2)
    all_top2.append(top_of_lines2)

for i in range(len(all_bottom1)):
    plt.subplot(2, 2, i+1)
    plt.vlines(np.arange(len(all_bottom1[i])), all_bottom1[i], all_top1[i])
    #plt.axhline(all_top1[i][-1])
    plt.vlines(np.arange(len(all_bottom2[i])), all_bottom2[i], all_top2[i])
plt.show()



rt_mz1 =  np.array( [[library[key]["iRT"],library[key]["prec_mz"]] for key in library])

lib_list = [library[key]["spectrum"][:,0] for key in library]
#rt_mz1 = np.array([[5, 415], [10, 355], [15, 660]])

"""giant list of precusor's fragments similar fragment count
each sublist is the current window
sublist of that sublist is each peptide that falls into current window range
each position inside that list represents a fragment, 
and the number there represents how many shared fragments 
that particular frag has to separate peptides with similar m/z and rt"""

split = []
for i in range(len(all_windows_split)):
    split.append(find_shared_frags_separate(all_windows_split[i]))

"""
totalavg = []
for windowscheme in split:
    
    avg = []
    for window in windowscheme:
        
        allpeptides = []
        for peptide in window:
            uniques = sum(1 for frag in peptide if frag == 0)/len(peptide)
            allpeptides.append(uniques)
        
        moreavg = sum(allpeptides)/len(allpeptides)
        
        avg.append(moreavg)
    moresavg = sum(avg)/len(avg)
    totalavg.append(moresavg)

     
    print("windowscheme")
    print(windowscheme)
    break
    

          
split1 = split[0]
split2 = split[1]
split3 = split[2]
split4 = split[3]

entirewindowscheme = []
for window in split4:
    entirewindow = []
    for peptide in window:
        uniques = np.sum(np.equal(peptide,0))/len(peptide)
        entirewindow.append(uniques)
        
    uniqueinonewindow = sum(entirewindow)/len(entirewindow)
    entirewindowscheme.append(uniqueinonewindow)

avgsplit1 = sum(entirewindowscheme)/len(entirewindowscheme)


avgsplits = []
for spliti in split:
    entirewindowscheme1 = []
    for window in spliti:
        entirewindow1 = []
        for peptide in window:
            uniques = np.sum(np.equal(peptide, 0))/len(peptide)
            entirewindow1.append(uniques)

        uniqueinoneqindow = sum(entirewindow1)/len(entirewindow1)
        entirewindowscheme1.append(uniqueinoneqindow)
    
    avg = sum(entirewindowscheme1)/len(entirewindowscheme1)
    avgsplits.append(avg)
""" 



splitdata = [[np.sum(np.equal(peptide, 0)) / len(peptide) for window in spliti for peptide in window] for spliti in split]
splitmedians = [np.median(data) for data in splitdata]

labels1 = ['2x4Da', '2x8Da', '2x16Da', '2x32Da']

plt.boxplot(
    [[np.sum(np.equal(peptide, 0)) / len(peptide) for window in spliti for peptide in window] for spliti in split], 
    showfliers=False, labels = labels1
)


x_positions_split = np.arange(1, len(splitmedians) + 1)


plt.plot(x_positions_split, splitmedians, color='blue', marker='o', linestyle='-', markersize=5, alpha = 0.5, label='2 Box Capture')


plt.ylabel("Fraction of Peaks Unique")
plt.xlabel("Window Orientation")
plt.legend()
plt.show()


twobyfour = splitdata[0]
twobyeight = splitdata[1]
twobysixteen = splitdata[2]
twobythirtytwo = splitdata[3]

 




together = find_shared_frags_together(all_windows_together)


labels = ['1x8Da', '1x16Da', '1x32Da', '1x64Da']
togetherdata = [[np.sum(np.equal(i,0))/len(i) for i in j] for j in together]

plt.boxplot([[np.sum(np.equal(i,0))/len(i) for i in j] for j in together],showfliers=False, labels = labels)

medianstogether = [np.median(data) for data in togetherdata]



x_positions_tog = np.arange(1, len(medianstogether) + 1)


plt.plot(x_positions_tog, medianstogether, color='red', marker='o', linestyle='-', alpha = 0.5, markersize=5, label='1 Box Capture')
plt.plot(x_positions_tog, splitmedians, color = 'blue', marker = 'o', markersize = 5, alpha = 0.5, label = "2 Box Capture")

plt.ylabel("Fraction of Peaks Unique")
plt.xlabel("Window Orientation")
plt.legend()
plt.show()


onebyeight = togetherdata[0]
onebysixteen = togetherdata[1]
onebythirtytwo = togetherdata[2]
onebysixtyfour = togetherdata[3]

plt.grid()
plt.hist(twobyeight, color = "blue", alpha = 0.5, label = "2x8Da window")
#plt.hist(onebyeight, color = "red", alpha = 0.5, label = "1x8Da window")
plt.legend()
plt.ylim([0, 10000])
#plt.yticks([0, 5000, 10000, 15000, 20000])
plt.xlabel("Fraction of unique fragments")
plt.ylabel("Frequency")
plt.show()

"""

plt.hist(twobyeight, color = "orange", alpha = 0.5, label = "2x8Da window")
plt.hist(onebyeight, color = "green", alpha = 0.3, label = "1x8Da window")
plt.legend()
plt.xlabel("Fraction of unique fragments")
plt.ylabel("Frequency")
plt.show()

    
    """

    
    
    
    
    
    
    
    
    
    
    
    