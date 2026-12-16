%Maps percent of humid-heat days in the Western US that are connected to 
%ARs and to the NAM, at each gridcell, from ERA5
%Lat/lon bounds of final figure: 25-50N, 125-100W

%Humid heat: 
    %original definition: local annual p95 daily-max Tw
    %new definition: local annual p90 Td
%AR days: defined from Guan-Waliser ERA5-based dataset
%Monsoon days: 
    %original definition: any day with >3% of annual precip in JJAS in WUS that is not an AR day
    %new definition (more inclusive): see below

%Figure shows relative risk (if AR days, monsoon days, and humid heat
%occurred with their climatological frequency but no relationship existed between them)

%Requires: ExtDriveC, ExternalDriveD


%%%%%ARRAYS THAT ARE THE LATEST MAIN DEFINITIONS:%%%%
%monsoon (binary): monsoondays_new
%monsoon flavors: monsoonflavors_hybrid
%ar: ardays
%humid heat (binary): bighhdays
%humid heat (pctiles): hi_alldays_pctiles or td_alldays_pctiles or utci_alldays_pctiles
%precip: precip_daily_allyears

%ORIGINAL DEFINITIONS:
%monsoon: monsoondays
%ar: ardays
%humid heat: humidheatdays

initialdatawrangling=1; %10 min per year; should no longer be needed as all subsequent outputs have been saved
    wrangle_ar=0;
    wrangle_pr=0;
    wrangle_tw=1;
definemonsoonarhumidheat_origdefns=0; %only AR defn is still operational, others are saved for historical traceability reasons
relriskanalysis=0; %3 min, or 20-30 min total
    monsoon='monsoonflavors_hybrid'; %monsoondays_new, monsoonflavors_hybrid, monsoonflavors_pure, or monsoonflavors_pure_onlysome
    %mflavors=[1;3;7;10;14;15]; %ordinates of nodes manually identified as monsoon flavors (as opposed to other weather types)
    %mflavors=[1;3;7;8;10;14;15;16;17;22]; %ordinates of nodes empirically identified as monsoon flavors (as opposed to other weather types)
    mflavors=[1:25]; %all nodes across the entire year, to see if there are non-monsoon ones that tend to promote humid heat
                %result: 1, 15, 16, 22 (search term "Results for relative risk of HH related to monsoon flavors" to see more detailed comments)
    ar='ardays';humidheat='humidheatdays'; %actual arrays will be assigned after they're reloaded
    saveresults=1;
relriskfigure=0; %1 min -- directly follows from relriskanalysis
    resultstouse='hybrid'; %'orig', 'flavors', 'hybrid'
        %note that these flavors are only applicable to the HH/monsoon risk ratio, not the HH/AR one
    reschoice='high'; %'high' plots at 0.25-deg resolution, 'low' at 1-deg
    mflavorstoplot=[1;15;22];
readpreciponly=0; %approx 45 min
readivt=0; %4 min
definemonsoondaysbyivtdir=0; %alternative monsoon-day definition; PAUSED
definearmonsoondaysbysomcluster=0; %read results from KS's implementation to define monsoon flavors
computeivtanoms=0; %20 sec
applyivtfilter=0; %spectral decomposition based on Park & Son 2024
definemonsoondaysbyivtspectralandprecip=0; %1 min; best purely local monsoon-definition approach
definemonsoon_hybridapproach=0; %**latest best approach** which combines local and regional aspects
readutci=0; %several hours; have downloaded data only south of 40N
readcalc_tdandhi=0; %10 min
computehourlytw=0; %HAVE NOT YET DONE
defineassesshumidheatdays=0; %1 min; produces plots of IVT direction and humid-heat propensity on AR and monsoon days
    definevia='td'; %whether to use UTCI or Td for defining humid heat; default 'td'
    complexity='high'; %'low' uses Td or UTCI>p95; 'high' uses the sum of Td/UTCI pctile and its change from the preceding day; default 'high'
    makefigs=0;
mapivt_aranddmonsoondays=0; %as a diagnostic for current defns
savedataforserverupload=0;
trysomethingnew=0;



icloud='~/Library/Mobile Documents/com~apple~CloudDocs/';
figloc=strcat(icloud,'General_Academics/Research/RCMES_Lee_2025-28/');
ardataloc='/Volumes/ExtDriveC/ARs/AR_Catalogues/'; %15 GB
twdataloc='/Volumes/ExternalDriveD/ERA5_6Hourly_Data_Tw/'; %170 GB
precipdataloc='/Volumes/ExternalDriveZ/ERA5_3hr_Precip/'; %60 GB
ivtdataloc='/Volumes/ExtDriveC/ARs/Moetal_ARauxiliarydataset/'; %20 GB
hourlymeteodataloc='/Volumes/ExtDriveC/ERA5_Hourly_SWNorthAmerica/'; %3 GB
procmeteoarraysloc='/Volumes/ExternalDriveZ/GarciaMartinez_heatdrought_savedarrays/'; %60 GB

nlons_full=1440;nlats_full=721; %global, quarter-degree, native ERA5 orientation
nlats_50n50s=401; 

jun1doy=152;sep30doy=273;numjjasdays=sep30doy-jun1doy+1;
y1=2001;y2=2001; %possible: 2001-2023
ny=y2-y1+1;

wus_w=-125;wus_e=-100;wus_s=25;wus_n=50; %boundaries of Western US
%Ordinates for quarter-degree arrays
row_n=(90-wus_n)*4+1;row_s=(90-wus_s)*4+1; %for global arrays
col_w=(wus_w+180)*4+1;col_e=(wus_e+180)*4+1; %for arrays centered on 0

nlons_wus=(wus_e-wus_w)*4+1;nlats_wus=(wus_n-wus_s)*4+1;
regtoplot='us-sw-small-alt'; %default



mlens=[31;28;31;30;31;30;31;31;30;31;30;31];


%Reload arrays as needed
exist frachhnearar_bytrial;
if ans==0
    f=load(strcat(figloc,'saved_arrays/saved_countsandfractions.mat'));
    frachhnearar_bytrial=f.frachhnearar_bytrial;
    frachhnearmonsoon_bytrial=f.frachhnearmonsoon_bytrial;
    frachhnearboth_bytrial=f.frachhnearboth_bytrial;
    hhc=f.hhc;hhneararc=f.hhneararc;hhnearmonsoonc=f.hhnearmonsoonc;hhnearbothc=f.hhnearbothc;
end
exist ardays;
if ans==0
    f=load(strcat(figloc,'saved_arrays/saved_days.mat'));
    ardays=f.ardays;monsoondays=f.monsoondays;humidheatdays=f.humidheatdays;bothdays=f.bothdays;
    monsoondays_new=f.monsoondays_new;
    monsoonflavors_pure=f.monsoonflavors_pure;monsoonflavors_pure_onlysome=f.monsoonflavors_pure_onlysome;
    monsoonflavors_hybrid=f.monsoonflavors_hybrid;%topflavor=f.topflavor;
end
exist ivtmags;
if ans==0
    f=load(strcat(figloc,'saved_arrays/ivtarrays.mat'));
    ivtmags=f.ivtmags;ivtmags_pctiles=f.ivtmags_pctiles;ivtmags_anoms=f.ivtmags_anoms;ivtdirs=f.ivtdirs;
end
exist lsmask;
if ans==0
    lsmask=recenter(ncread(strcat(icloud,'General_Academics/Research/KeyFiles/lsmaskquarterdegree.nc'),'lsm')');
    lsmask=lsmask(row_n:row_s,col_w:col_e);
end
exist bighhdays;
if ans==0
    tmp=load(strcat(figloc,'saved_arrays/humidheatarrays.mat'));
    bighhdays=tmp.bighhdays;
end
exist td_alldays_pctiles;if ans==0;f=load(strcat(figloc,'saved_arrays/tdarrays.mat'));td_alldays_pctiles=f.td_alldays_pctiles;clear f;end
exist hi_alldays_pctiles;if ans==0;f=load(strcat(figloc,'saved_arrays/hiarrays.mat'));hi_alldays_pctiles=f.hi_alldays_pctiles;clear f;end
exist utci_alldays_pctiles;if ans==0;f=load(strcat(figloc,'saved_arrays/utciarrays.mat'));utci_alldays_pctiles=f.utci_alldays_pctiles;clear f;end
exist precip_daily_allyears;
if ans==0
    tmp=load(strcat(figloc,'saved_arrays/preciparrays.mat'));
    precip_daily_allyears=tmp.precip_daily_allyears;
end


%Monsoondays_new is based on local IVT/precip; monsoondays_fromsomclusters is
%based on regional IVT clustering; monsoonflavors_hybrid combines the two and is the LATEST AND BEST APPROACH
if strcmp(monsoon,'monsoondays_new')
    monsoonarr=monsoondays_new;
elseif strcmp(monsoon,'monsoonflavors_pure_onlysome')
    monsoonarr=monsoondays_pure_onlysome;
elseif strcmp(monsoon,'monsoonflavors_pure')
    monsoonarr=monsoonflavors_pure;
elseif strcmp(monsoon,'monsoonflavors_hybrid')
    monsoonarr=monsoonflavors_hybrid;
end
if strcmp(ar,'ardays');ararr=ardays;end
if strcmp(humidheat,'humidheatdays');humidheatarr=humidheatdays;end

%Initial grid set-up, etc.
cataloguename='globalARcatalog_ERA5_1940-2024_v4.0.nc';
myfname=strcat(ardataloc,cataloguename);
tstart=DaysApart(12,31,1939,1,1,2020)*4-3;ylen=366;tstop=tstart+ylen*4-1;nt=tstop-tstart+1;
ardataset=squeeze(ncread(myfname,'shapemap',[1 1 1 tstart 1],[nlons_full nlats_full 1 nt 1]));
lat1d=ncread(myfname,'lat');lon1d=ncread(myfname,'lon');
[lat2d,lon2d]=latlon_2dfrom1d(lat1d,lon1d);lat2d=lat2d';lon2d=lon2d';lon2d_centered=recenter(lon2d);
lat2d_wus=lat2d(row_n:row_s,col_w:col_e);
lon2d_wus=lon2d_centered(row_n:row_s,col_w:col_e);



if initialdatawrangling==1
    for y=y1:y2
        if rem(y,4)==0;ylen=366;else;ylen=365;end
        relyr=y-y1+1;
    
        tstart=DaysApart(12,31,1939,1,1,y)*4-3;
        
        %Part A: Preliminary data-wrangling

        %1. Read in AR dataset (20 sec per year)
        if wrangle_ar==1
            %Note that data are 6-hourly
            tstop=tstart+ylen*4-1;nt=tstop-tstart+1;
            ardataset=squeeze(ncread(myfname,'shapemap',[1 1 1 tstart 1],[nlons_full nlats_full 1 nt 1]));
            lat1d=ncread(myfname,'lat');lon1d=ncread(myfname,'lon');
            [lat2d,lon2d]=latlon_2dfrom1d(lat1d,lon1d);
            ardataset=permute(ardataset,[2 1 3]);lat2d=lat2d';lon2d=lon2d'; %centered on 180
            
            %Center on 0 (10 sec)
            ardata_centered=NaN.*ones(nlats_full,nlons_full,ylen*4);
            for dim3=1:size(ardataset,3)
                thisslice=ardataset(:,:,dim3);
                ardata_centered(:,:,dim3)=recenter(thisslice);
            end
            lon2d_centered=recenter(lon2d);
            clear ardataset;
            
            %Trim to western US (10 sec)
            ar_6hr=ardata_centered(row_n:row_s,col_w:col_e,:);clear ardata_centered;
            lat2d_wus=lat2d(row_n:row_s,col_w:col_e);
            lon2d_wus=lon2d_centered(row_n:row_s,col_w:col_e);
            
            %Convert to daily (requirement: >=2 timesteps)
            ar_daily_tmp=NaN.*ones(nlats_wus,nlons_wus,ylen);
            for timestep=4:4:ylen*4
                ar_daily_tmp(:,:,timestep/4)=squeeze(sum(~isnan(ar_6hr(:,:,timestep-3:timestep)),3));
            end
            ar_daily=ar_daily_tmp>=2;clear ar_daily_tmp;
        end
        
        
        %2. Read in ERA5 precip dataset
        if wrangle_pr==1
            %3-hourly
            precip_3hr=permute(ncread(strcat(precipdataloc,'precip_50n50s_',num2str(y),'.nc'),'tp'),[2 1 3]); %centered on 0
            lat1d_50n50s=ncread(strcat(precipdataloc,'precip_50n50s_',num2str(y),'.nc'),'latitude');
            lon1d_50n50s=ncread(strcat(precipdataloc,'precip_50n50s_',num2str(y),'.nc'),'longitude');
            [lat2d_50n50s,lon2d_50n50s]=latlon_2dfrom1d(lat1d_50n50s,lon1d_50n50s);
            lat2d_50n50s=lat2d_50n50s';lon2d_50n50s=lon2d_50n50s';
        
            %Convert precip to 6-hourly and trim to western US (15 sec)
            precip_3hr=precip_3hr(row_n-160:row_s-160,col_w:col_e,:);
            precip_6hr=NaN.*ones(nlons_wus,nlats_wus,ylen*4);
            for hr=2:2:ylen*8;precip_6hr(:,:,hr/2)=squeeze(mean(precip_3hr(:,:,hr-1:hr),3));end
            clear precip_3hr;
            
            %Convert to daily -- units are meters
            precip_daily=NaN.*ones(nlats_wus,nlons_wus,ylen);
            for timestep=4:4:ylen*4
                precip_daily(:,:,timestep/4)=squeeze(mean(precip_6hr(:,:,timestep-3:timestep),3));
            end
            precip_daily=precip_daily.*4;clear precip_6hr;
        end
        
        
    
        %3. Read in ERA5 Tw dataset (3 min), then compute extreme days based on Tw_max
        if wrangle_tw==1
            %3-hourly
            f=load(strcat(twdataloc,'tw_world_',num2str(y),'.mat'));
            tw_3hr=permute(f.tw2m,[2 1 3]);clear f;
        
            %Convert to 6-hourly
            tw_6hr=NaN.*ones(nlats_full,nlons_full,ylen*4);
            for hr=2:2:ylen*8;tw_6hr(:,:,hr/2)=squeeze(mean(tw_3hr(:,:,hr-1:hr),3));end
            clear tw_3hr;
        
            %Center on 0
            tw_6hr_centered=NaN.*ones(nlats_full,nlons_full,ylen*4);
            for dim3=1:size(tw_6hr,3)
                thisslice=tw_6hr(:,:,dim3);
                tw_6hr_centered(:,:,dim3)=recenter(thisslice);
            end
            clear tw_6hr;
        
            %Trim to Western US
            tw_6hr=tw_6hr_centered(row_n:row_s,col_w:col_e,:);
            
            %Convert to daily max
            tw_daily=NaN.*ones(nlats_wus,nlons_wus,ylen);
            for timestep=4:4:ylen*4
                tw_daily(:,:,timestep/4)=squeeze(max(tw_6hr(:,:,timestep-3:timestep),[],3));
            end
            clear tw_6hr;

            save(strcat(figloc,'tw_daily_2001.mat'),'tw_daily');
        end
    end
end

if definemonsoonarhumidheat_origdefns==1
    monsoondays=NaN.*ones(nlats_wus,nlons_wus,366,ny);
    ardays=NaN.*ones(nlats_wus,nlons_wus,366,ny);
    humidheatdays=NaN.*ones(nlats_wus,nlons_wus,366,ny);
        
    for y=y1:y2 
        %1. At each gridcell, find monsoon days and AR days
        %Monsoon days: JJAS days in the Southwest US with >=3% of annual precip
        for i=1:size(lat2d_wus,1)
            for j=1:size(lat2d_wus,2)
                annprecip=sum(precip_daily(i,j,:));
        
                thislat=lat2d_wus(i,j);
                thislon=lon2d_wus(i,j);
        
                %Is this point in the SW US?
                if thislat>=27 && thislat<=42 && thislon>=-125 && thislon<=-100
                    for doy=1:ylen
                        %Is this day in JJAS?
                        if doy>=jun1doy && doy<=sep30doy
                            %Does this day exceed 3% of annual precip?
                            if precip_daily(i,j,doy)>=0.03*annprecip
                                monsoondays(i,j,doy,relyr)=1;
                            else
                                monsoondays(i,j,doy,relyr)=0;
                            end
                        end
                    end
                end
        
                %Is this an AR day?
                for doy=1:ylen
                    if ar_daily(i,j,doy)==1
                        ardays(i,j,doy,relyr)=1;
                    else
                        ardays(i,j,doy,relyr)=0;
                    end
                end
            end
        end
        
        
        %2. At each gridcell, define humid heat as the annual 95th pctile (10 sec)
        for i=1:size(lat2d_wus,1)
            for j=1:size(lat2d_wus,2)
                thisp95=quantile(squeeze(tw_daily(i,j,:)),0.95);
                for doy=1:ylen
                    if tw_daily(i,j,doy)>=thisp95
                        humidheatdays(i,j,doy,relyr)=1;
                    else
                        humidheatdays(i,j,doy,relyr)=0;
                    end
                end
            end
        end
    end

    save(strcat(figloc,'saved_days.mat'),'ardays','monsoondays','humidheatdays','-append');
end


%Commencement of real analysis
if relriskanalysis==1
   
    if ndims(monsoonarr)==2 %SOM/cluster-based monsoon definition (aggregated or as flavors)
        tmp=permute(repmat(monsoonarr,[1 1 nlats_wus nlons_wus]),[3 4 1 2]);monsoonarr=tmp;clear tmp;
    end
       
    if strcmp(monsoon,'monsoondays_new');numloops=1;else;numloops=length(mflavors);end

    for loop=1:numloops
        hhc=NaN.*ones(nlats_wus,nlons_wus,ny); %lat | lon | year
        hhnearmonsoonc=NaN.*ones(nlats_wus,nlons_wus,ny); %lat | lon | year
        hhneararc=NaN.*ones(nlats_wus,nlons_wus,ny); %lat | lon | year
        hhnearbothc=NaN.*ones(nlats_wus,nlons_wus,ny); %lat | lon | year

        if strcmp(monsoon,'monsoondays_new')
            monsoonarrtouse=monsoonarr;
        else
            monsoonarrtouse=monsoonarr==mflavors(loop);
        end
        for y=1:ny
            %How many humid-heat days are within 1 day of an AR or monsoon day?
            neararc=zeros(nlats_wus,nlons_wus);nearmonsoonc=zeros(nlats_wus,nlons_wus);nearbothc=zeros(nlats_wus,nlons_wus);
            for i=1:nlats_wus
                for j=1:nlons_wus
                    for doy=1:ylen
                        if humidheatarr(i,j,doy,y)==1
                            nearar=0;
                            if ararr(i,j,doy,y)==1 %humid heat and AR on same day
                                neararc(i,j)=neararc(i,j)+1;nearar=1;
                            elseif doy>=2 && doy<=ylen-1
                                if ararr(i,j,doy-1,y)==1 || ararr(i,j,doy+1,y)==1
                                    neararc(i,j)=neararc(i,j)+1;nearar=1;
                                end
                            elseif doy==1
                                if ararr(i,j,doy+1,y)==1;neararc(i,j)=neararc(i,j)+1;nearar=1;end
                            elseif doy==ylen
                                if ararr(i,j,doy-1,y)==1;neararc(i,j)=neararc(i,j)+1;nearar=1;end
                            end
            
                            nearmonsoon=0;
                            if monsoonarrtouse(i,j,doy,y)==1 %humid heat and monsoon on same day
                                nearmonsoonc(i,j)=nearmonsoonc(i,j)+1;nearmonsoon=1;
                            elseif doy>=2 && doy<=ylen-1
                                if monsoonarrtouse(i,j,doy-1,y)==1 || monsoonarrtouse(i,j,doy+1,y)==1
                                    nearmonsoonc(i,j)=nearmonsoonc(i,j)+1;nearmonsoon=1;
                                end
                            elseif doy==1
                                if monsoonarrtouse(i,j,doy+1,y)==1;nearmonsoonc(i,j)=nearmonsoonc(i,j)+1;nearmonsoon=1;end
                            elseif doy==ylen
                                if monsoonarrtouse(i,j,doy-1,y)==1;nearmonsoonc(i,j)=nearmonsoonc(i,j)+1;nearmonsoon=1;end
                            end
        
                            if nearar==1 && nearmonsoon==1
                                nearbothc(i,j)=nearbothc(i,j)+1;
                            end
                        end
                    end
        
                    %Save into multi-year array
                    hhc(i,j,y)=sum(humidheatarr(i,j,:,y)==1);
                    hhneararc(i,j,y)=neararc(i,j);
                    hhnearmonsoonc(i,j,y)=nearmonsoonc(i,j);
                    hhnearbothc(i,j,y)=nearbothc(i,j);
                end
            end
        end

        if saveresults==1
            if strcmp(monsoon,'monsoondays_new')
                save(strcat(figloc,'saved_countsandfractions.mat'),'hhc','hhneararc','hhnearmonsoonc','hhnearbothc','-append');
            elseif strcmp(monsoon,'monsoonflavors_pure') || strcmp(monsoon,'monsoonflavors_pure_onlysome')
                save(strcat(figloc,'saved_countsandfractions_pureflavor',num2str(mflavors(loop)),'.mat'),'hhc','hhneararc','hhnearmonsoonc','hhnearbothc');
            elseif strcmp(monsoon,'monsoonflavors_hybrid')
                save(strcat(figloc,'saved_countsandfractions_hybridflavor',num2str(mflavors(loop)),'.mat'),'hhc','hhneararc','hhnearmonsoonc','hhnearbothc');
            end
        end
    end
    
    %Also need to determine # of HH days near AR and monsoon days that would be expected
        %given the climo frequency of AR and monsoon days *during JJAS* at each gridcell
    %Runtime: 2 min, or 15 min for flavors (with 100 trials)
    for loop=1:numloops
    %for loop=1:2
        if strcmp(monsoon,'monsoondays_new')
            monsoonarrtouse=monsoonarr;
        else %each loop is a flavor
            monsoonarrtouse=monsoonarr==mflavors(loop);
        end

        numtrials=10;
        tmp=(ararr+monsoonarrtouse)./2;bothdays=tmp==1;
        frachhnearar_bytrial=NaN.*ones(numtrials,nlats_wus,nlons_wus);
        frachhnearmonsoon_bytrial=NaN.*ones(numtrials,nlats_wus,nlons_wus);
        frachhnearboth_bytrial=NaN.*ones(numtrials,nlats_wus,nlons_wus);
        for i=1:nlats_wus
            for j=1:nlons_wus
                numjjasardays=squeeze(sum(sum(ararr(i,j,jun1doy:sep30doy,:)))); %total across all years in analysis period
                numjjasmonsoondays=squeeze(sum(sum(monsoonarrtouse(i,j,jun1doy:sep30doy,:),'omitnan'),'omitnan')); 
                numjjasbothdays=squeeze(sum(sum(bothdays(i,j,jun1doy:sep30doy,:)))); 
                numjjashhdays=squeeze(sum(sum(humidheatarr(i,j,jun1doy:sep30doy,:)))); 

                if lsmask(i,j)>=0.5 && numjjasmonsoondays>=20 %land point with a sufficiently large sample size
                    for trial=1:numtrials
                        %Note that in each random timeseries, the same number
                            %of 'hit' days are laid out in a different temporal arrangement
                        rand_ar=zeros(numjjasdays*ny,1);rand_monsoon=zeros(numjjasdays*ny,1);
                        rand_both=zeros(numjjasdays*ny,1);rand_hh=zeros(numjjasdays*ny,1);
                        for minitrial=1:numjjasardays;val=round(rand*numjjasdays*ny);if val==0;val=1;end;rand_ar(val)=1;end
                        for minitrial=1:numjjasmonsoondays;val=round(rand*numjjasdays*ny);if val==0;val=1;end;rand_monsoon(val)=1;end
                        for minitrial=1:numjjasbothdays;val=round(rand*numjjasdays*ny);if val==0;val=1;end;rand_both(val)=1;end
                        
                        for minitrial=1:numjjashhdays;val=round(rand*numjjasdays*ny);if val==0;val=1;end;rand_hh(val)=1;end
                
                        %What fraction of HH days are near each day type (i.e. what fraction of HH days are near ARs or monsoon just due to randomness)?
                        c_nearar=0;c_nearmonsoon=0;c_nearboth=0;
                        for myday=1:numjjasdays*ny
                            if rand_hh(myday)==1
                                if myday==1
                                    if sum(rand_ar(myday:myday+1))>=1;c_nearar=c_nearar+1;end
                                    if sum(rand_monsoon(myday:myday+1))>=1;c_nearmonsoon=c_nearmonsoon+1;end
                                    if sum(rand_both(myday:myday+1))>=1;c_nearboth=c_nearboth+1;end
                                elseif myday==numjjasdays*ny
                                    if sum(rand_ar(myday-1:myday))>=1;c_nearar=c_nearar+1;end
                                    if sum(rand_monsoon(myday-1:myday))>=1;c_nearmonsoon=c_nearmonsoon+1;end
                                    if sum(rand_both(myday-1:myday))>=1;c_nearboth=c_nearboth+1;end
                                else
                                    if sum(rand_ar(myday-1:myday+1))>=1;c_nearar=c_nearar+1;end
                                    if sum(rand_monsoon(myday-1:myday+1))>=1;c_nearmonsoon=c_nearmonsoon+1;end
                                    if sum(rand_both(myday-1:myday+1))>=1;c_nearboth=c_nearboth+1;end
                                end
                            end
                        end
                        frachhnearar_bytrial(trial,i,j)=c_nearar/sum(rand_hh);
                        frachhnearmonsoon_bytrial(trial,i,j)=c_nearmonsoon/sum(rand_hh);
                        frachhnearboth_bytrial(trial,i,j)=c_nearboth/sum(rand_hh);
                    end
                end
            end
        end
    
        if saveresults==1
            if strcmp(monsoon,'monsoondays_new')
                save(strcat(figloc,'saved_countsandfractions.mat'),'frachhnearar_bytrial','frachhnearmonsoon_bytrial','frachhnearboth_bytrial',...
                    'hhc','hhneararc','hhnearmonsoonc','hhnearbothc','-append');
                save(strcat(figloc,'saved_days.mat'),'bothdays','-append');clear bothdays;
            elseif strcmp(monsoon,'monsoonflavors_pure') || strcmp(monsoon,'monsoonflavors_pure_onlysome')
                save(strcat(figloc,'saved_countsandfractions_pureflavor',num2str(mflavors(loop)),'.mat'),...
                    'frachhnearar_bytrial','frachhnearmonsoon_bytrial','frachhnearboth_bytrial','-append');
                save(strcat(figloc,'saved_days_pureflavor',num2str(mflavors(loop)),'.mat'),'bothdays');clear bothdays;
            elseif strcmp(monsoon,'monsoonflavors_hybrid')
                save(strcat(figloc,'saved_countsandfractions_hybridflavor',num2str(mflavors(loop)),'.mat'),...
                    'frachhnearar_bytrial','frachhnearmonsoon_bytrial','frachhnearboth_bytrial','-append');
                save(strcat(figloc,'saved_days_hybridflavor',num2str(mflavors(loop)),'.mat'),'bothdays');clear bothdays;
            end
        end
    end


    %A few derived metrics from the above loop
    for loop=1:numloops
        if strcmp(monsoon,'monsoonflavors_pure') || strcmp(monsoon,'monsoonflavors_pure_onlysome')
            tmp=load(strcat(figloc,'saved_countsandfractions_pureflavor',num2str(mflavors(loop)),'.mat'));
            frachhnearar_bytrial=tmp.frachhnearar_bytrial;
            frachhnearmonsoon_bytrial=tmp.frachhnearmonsoon_bytrial;
            frachhnearboth_bytrial=tmp.frachhnearboth_bytrial;
            hhc=tmp.hhc;hhneararc=tmp.hhneararc;hhnearmonsoonc=tmp.hhnearmonsoonc;hhnearbothc=tmp.hhnearbothc;
        elseif strcmp(monsoon,'monsoonflavors_hybrid')
            tmp=load(strcat(figloc,'saved_countsandfractions_hybridflavor',num2str(mflavors(loop)),'.mat'));
            frachhnearar_bytrial=tmp.frachhnearar_bytrial;
            frachhnearmonsoon_bytrial=tmp.frachhnearmonsoon_bytrial;
            frachhnearboth_bytrial=tmp.frachhnearboth_bytrial;
            hhc=tmp.hhc;hhneararc=tmp.hhneararc;hhnearmonsoonc=tmp.hhnearmonsoonc;hhnearbothc=tmp.hhnearbothc;
        end
    
        climo_frachhnearar=squeeze(mean(hhneararc,3,'omitnan'))./squeeze(mean(hhc,3,'omitnan'));
        climo_frachhnearmonsoon=squeeze(mean(hhnearmonsoonc,3,'omitnan'))./squeeze(mean(hhc,3,'omitnan'));
        climo_frachhnearboth=squeeze(mean(hhnearbothc,3,'omitnan'))./squeeze(mean(hhc,3,'omitnan'));
        
        frachhnearar_trialmean=squeeze(mean(frachhnearar_bytrial)); %result if random
        frachhnearmonsoon_trialmean=squeeze(mean(frachhnearmonsoon_bytrial)); %result if random
        frachhnearboth_trialmean=squeeze(mean(frachhnearboth_bytrial)); %result if random
        
        relrisk_hhnearar=climo_frachhnearar./frachhnearar_trialmean;
        relrisk_hhnearmonsoon=climo_frachhnearmonsoon./frachhnearmonsoon_trialmean;
        relrisk_hhnearboth=climo_frachhnearboth./frachhnearboth_trialmean;
        
        %figure(loop*10);clf;imagescnan(relrisk_hhnearmonsoon);clim([0 2]);colormap(colormaps('t','more','not'));colorbar;
        %figure(loop*10+1);clf;imagescnan(climo_frachhnearmonsoon);colorbar;
        %figure(loop*10+2);clf;imagescnan(frachhnearmonsoon_trialmean);colorbar;

        %Results for relative risk of HH related to monsoon flavors:
        %node 1 strongly positive for s Nevada, n Arizona, n New Mexico
        %node 15 strongly positive for Chihuahua, w Texas, s New Mexico
        %node 16 moderately positive for Sinaloa
        %node 22 strongly positive for Sonora and S Baja
        
        %...no other patterns of interest
    end
end


%Zoom in on Western US
%imsq(relrisk_hhnearar(1:101,941:1041));caxis([0 3]); %25-50N, 125-100W
%imsq(relrisk_hhnearmonsoon(1:101,941:1041));caxis([0 3]); %25-50N, 125-100W
%imsq(relrisk_hhnearboth(1:101,941:1041));caxis([0 3]); %25-50N, 125-100W


%Make figure: relative risk of humid heat in association with monsoon activity
if relriskfigure==1
    %Choose array to plot
    if strcmp(resultstouse,'orig')
        numloops=1;
    elseif strcmp(resultstouse,'flavors') || strcmp(resultstouse,'hybrid')
        numloops=length(mflavorstoplot);
    end

    for loop=1:numloops
        if strcmp(resultstouse,'flavors')
            tmp=load(strcat(figloc,'saved_arrays/saved_countsandfractions_pureflavor',num2str(mflavorstoplot(loop)),'.mat'));
        elseif strcmp(resultstouse,'hybrid')
            tmp=load(strcat(figloc,'saved_arrays/saved_countsandfractions_hybridflavor',num2str(mflavorstoplot(loop)),'.mat'));
        elseif strcmp(resultstouse,'orig')
            tmp=load(strcat(figloc,'saved_arrays/saved_countsandfractions.mat'));
        end
        frachhnearar_bytrial=tmp.frachhnearar_bytrial;
        frachhnearmonsoon_bytrial=tmp.frachhnearmonsoon_bytrial;
        frachhnearboth_bytrial=tmp.frachhnearboth_bytrial;
        hhc=tmp.hhc;hhneararc=tmp.hhneararc;hhnearmonsoonc=tmp.hhnearmonsoonc;hhnearbothc=tmp.hhnearbothc;

        climo_frachhnearar=squeeze(mean(hhneararc,3,'omitnan'))./squeeze(mean(hhc,3,'omitnan'));
        climo_frachhnearmonsoon=squeeze(mean(hhnearmonsoonc,3,'omitnan'))./squeeze(mean(hhc,3,'omitnan'));
        climo_frachhnearboth=squeeze(mean(hhnearbothc,3,'omitnan'))./squeeze(mean(hhc,3,'omitnan'));
        
        frachhnearar_trialmean=squeeze(mean(frachhnearar_bytrial)); %result if random
        frachhnearmonsoon_trialmean=squeeze(mean(frachhnearmonsoon_bytrial)); %result if random
        frachhnearboth_trialmean=squeeze(mean(frachhnearboth_bytrial)); %result if random
        
        relrisk_hhnearar=climo_frachhnearar./frachhnearar_trialmean;
        relrisk_hhnearmonsoon=climo_frachhnearmonsoon./frachhnearmonsoon_trialmean;
        relrisk_hhnearboth=climo_frachhnearboth./frachhnearboth_trialmean;
        

        %Reduced-resolution arrays
        reducfactor=4; %e.g. 4 if plotting at 1-deg and original data is 0.25-deg
        nlt=nlats_wus-1;nln=nlons_wus-1;
        rr_hhnearmonsoon_reduc=NaN.*ones(nlt/reducfactor,nln/reducfactor);
        rr_hhnearar_reduc=NaN.*ones(nlt/reducfactor,nln/reducfactor);
        lat2d_reduc=NaN.*ones(nlt/reducfactor,nln/reducfactor);lon2d_reduc=NaN.*ones(nlt/reducfactor,nln/reducfactor);
        for i=reducfactor:reducfactor:nlt
            for j=reducfactor:reducfactor:nln
                rr_hhnearmonsoon_reduc(i/reducfactor,j/reducfactor)=mean(mean(relrisk_hhnearmonsoon(i-(reducfactor-1):i,j-(reducfactor-1):j),'omitnan'),'omitnan');
                rr_hhnearar_reduc(i/reducfactor,j/reducfactor)=mean(mean(relrisk_hhnearar(i-(reducfactor-1):i,j-(reducfactor-1):j),'omitnan'),'omitnan');
                lat2d_reduc(i/reducfactor,j/reducfactor)=mean(mean(lat2d_wus(i-(reducfactor-1):i,j-(reducfactor-1):j)));
                lon2d_reduc(i/reducfactor,j/reducfactor)=mean(mean(lon2d_wus(i-(reducfactor-1):i,j-(reducfactor-1):j)));
            end
        end
    
        %Full-resolution arrays
        rr_hhnearmonsoon_full=NaN.*ones(nlt,nln);rr_hhnearar_full=NaN.*ones(nlt,nln);
        lat2d_full=NaN.*ones(nlt,nln);lon2d_full=NaN.*ones(nlt,nln);
        for i=1:nlt
            for j=1:nln
                rr_hhnearmonsoon_full(i,j)=relrisk_hhnearmonsoon(i,j);
                rr_hhnearar_full(i,j)=relrisk_hhnearar(i,j);
                lat2d_full(i,j)=lat2d_wus(i,j);
                lon2d_full(i,j)=lon2d_wus(i,j);
            end
        end
        
        
        figure(13);clf;hold on;
        curpart=1;highqualityfiguresetup;
        set(gca,'visible','off');
        
        %Set up array and colormap
        if strcmp(reschoice,'low')
            hhnm=rr_hhnearmonsoon_reduc;hhna=rr_hhnearar_reduc;lat2d=lat2d_reduc;lon2d=lon2d_reduc;
        elseif strcmp(reschoice,'high')
            hhnm=rr_hhnearmonsoon_full;hhna=rr_hhnearar_full;lat2d=lat2d_full;lon2d=lon2d_full;
        end
    
        converttonan=isinf(hhnm);hhnm(converttonan)=NaN; %Otherwise, Inf data (which are bad) are confusingly included in some plots and not others...
        converttonan=isinf(hhna);hhna(converttonan)=NaN;
    
        %Omit data outside typical monsoon region (118W and west)
        toofarwest=lon2d<-118.5;hhnm(toofarwest)=NaN;
    
        maxfactor=3;
        [cmapbelow1,cmapabove1,cbticks_below1,cbticks_above1,cbticklabels_below1]=fractionalcolormap(maxfactor,colormaps('q','more','not'));
        
        if loop==1;maxfigloop=2;else;maxfigloop=1;end %HH/AR version only needs to be done once
        for figloop=1:maxfigloop %HH/monsoon, then HH/AR
            if figloop==1;thisarr=hhnm;fignamepart='hhnearmonsoon';elseif figloop==2;thisarr=hhna;fignamepart='hhnearar';end
    
            caxismina=1/maxfactor;caxismaxa=1;caxisstep=0.1;
            relrisk_below1=thisarr.*(thisarr<caxismaxa);
            invalid=relrisk_below1==0;relrisk_below1(invalid)=NaN;
            hAxesa=axes;cmapa=colormap(hAxesa,gray);
            
            data={lat2d;lon2d;relrisk_below1};
            vararginnew={'datatounderlay';data;'underlaycaxismin';caxismina;'underlaycaxismax';caxismaxa;'mystepunderlay';caxisstep;...
                'underlaycolormap';cmapbelow1;'variable';'temperature';'overlaynow';0;...
                'conttoplot';'North America';'nonewfig';1;'nanstransparent';1;'colorbarposition';[0.9 0.1 0.02 0.4];'colorbarfontsize';12;...
                'colorbarticks';cbticks_below1;'colorbarticklabels';cbticklabels_below1};
            datatype='custom';region=regtoplot;
            plotModelData(data,region,vararginnew,datatype);
            
            caxisminb=1;caxismaxb=maxfactor;caxisstep=1/maxfactor;
            relrisk_above1=thisarr.*(thisarr>caxismaxa);
            invalid=relrisk_above1==0;relrisk_above1(invalid)=NaN;
            hAxesb=axes;cmapb=colormap(hAxesb,gray);
            
            data={lat2d_full;lon2d_full;relrisk_above1};
            vararginnew={'datatounderlay';data;'underlaycaxismin';caxisminb;'underlaycaxismax';caxismaxb;'mystepunderlay';caxisstep;...
                'underlaycolormap';cmapabove1;'variable';'temperature';'overlaynow';0;...
                'conttoplot';'North America';'nonewfig';1;'nanstransparent';1;'colorbarposition';[0.9 0.5 0.02 0.4];...
                'colorbarfontsize';12;'colorbarticks';cbticks_above1};
            datatype='custom';region=regtoplot;
            plotModelData(data,region,vararginnew,datatype);
            
            set(gcf,'color','w');saveasjpg=1;
            if strcmp(resultstouse,'flavors')
                figname=strcat('relriskfig_',fignamepart,'_',reschoice,'res_pureflavor',num2str(mflavorstoplot(loop)));
            elseif strcmp(resultstouse,'hybrid')
                figname=strcat('relriskfig_',fignamepart,'_',reschoice,'res_hybridflavor',num2str(mflavorstoplot(loop)));
            elseif strcmp(resultstouse,'orig')
                figname=strcat('relriskfig_',fignamepart,'_',reschoice,'res');
            end
            curpart=2;highqualityfiguresetup;
        end
    end
end



if readpreciponly==1
    precip_daily_allyears=NaN.*ones(nlats_wus,nlons_wus,366,ny);
    for y=y1:y2
        if rem(y,4)==0;ylen=366;else;ylen=365;end
        relyr=y-y1+1;

        %2. Read in ERA5 precip dataset
        %3-hourly
        precip_3hr=permute(ncread(strcat(precipdataloc,'precip_50n50s_',num2str(y),'.nc'),'tp'),[2 1 3]); %centered on 0
        lat1d_50n50s=ncread(strcat(precipdataloc,'precip_50n50s_',num2str(y),'.nc'),'latitude');
        lon1d_50n50s=ncread(strcat(precipdataloc,'precip_50n50s_',num2str(y),'.nc'),'longitude');
        [lat2d_50n50s,lon2d_50n50s]=latlon_2dfrom1d(lat1d_50n50s,lon1d_50n50s);
        lat2d_50n50s=lat2d_50n50s';lon2d_50n50s=lon2d_50n50s';

        %Convert precip to 6-hourly and trim to western US (15 sec)
        precip_3hr=precip_3hr(row_n-160:row_s-160,col_w:col_e,:);
        precip_6hr=NaN.*ones(nlons_wus,nlats_wus,ylen*4);
        for hr=2:2:ylen*8;precip_6hr(:,:,hr/2)=squeeze(mean(precip_3hr(:,:,hr-1:hr),3)).*2;end
        clear precip_3hr;
        
        %Convert to daily
        precip_daily=NaN.*ones(nlats_wus,nlons_wus,ylen);
        for timestep=4:4:ylen*4
            precip_daily(:,:,timestep/4)=squeeze(mean(precip_6hr(:,:,timestep-3:timestep),3));
        end
        precip_daily=precip_daily.*4;clear precip_6hr;

        %Save to big array
        precip_daily_allyears(:,:,1:ylen,relyr)=precip_daily(:,:,1:ylen);
    end
    save(strcat(figloc,'saved_arrays/preciparrays.mat'),'precip_daily_allyears','-append');

    %Define summer high-precip days as those with >1% of annual precip on a single JJAS day
    %Alternatively, consider days with >0.5% or >2% of annual precip on a single JJAS day
    summer0p5pctprecipdays=NaN.*ones(size(precip_daily_allyears));
    summer1pctprecipdays=NaN.*ones(size(precip_daily_allyears));
    summer2pctprecipdays=NaN.*ones(size(precip_daily_allyears));
    for i=1:nlats_wus
        for j=1:nlons_wus
            for y=y1:y2
                if rem(y,4)==0;ylen=366;else;ylen=365;end
                annprecip=sum(precip_daily_allyears(i,j,:,y-y1+1),'omitnan');
                for d=1:ylen
                    dayprecip=precip_daily_allyears(i,j,d,y-y1+1);
                    if d>=152 && d<=273 && dayprecip>0.02*annprecip
                        summer2pctprecipdays(i,j,d,y-y1+1)=1;
                    elseif d>=152 && d<=273 && dayprecip>0.01*annprecip
                        summer1pctprecipdays(i,j,d,y-y1+1)=1;
                    elseif d>=152 && d<=273 && dayprecip>0.005*annprecip
                        summer0p5pctprecipdays(i,j,d,y-y1+1)=1;
                    end
                end
            end
            %Troubleshooting: total number of such days
            totalshpdays(i,j)=sum(sum(summer1pctprecipdays(i,j,:,:),'omitnan'),'omitnan');
        end
    end
    save(strcat(figloc,'preciparrays.mat'),'summer2pctprecipdays','summer1pctprecipdays','summer0p5pctprecipdays','-append');
end


if readivt==1
    %Note that IVT data is already trimmed/saved for WUS
    ivtdirs=NaN.*ones(nlats_wus,nlons_wus,366,ny);
    ivtmags=NaN.*ones(nlats_wus,nlons_wus,366,ny);
    for y=y1:y2
        if rem(y,4)==0;ylen=366;else;ylen=365;end
        relyr=y-y1+1;
        doy_mstart=1;

        for m=1:12
            if m<=9;zm='0';else;zm='';end
            if m==2 && ylen==366;mlen=29;else;mlen=mlens(m);end
            doy_mend=doy_mstart+mlen-1;

            %Read IVT (6-hourly)
            qu=ncread(strcat(ivtdataloc,'era5dara_sel_',num2str(y),zm,num2str(m),'.nc'),'Qu');
            qv=ncread(strcat(ivtdataloc,'era5dara_sel_',num2str(y),zm,num2str(m),'.nc'),'Qv');

            qu_daily=NaN.*ones(nlats_wus,nlons_wus,mlen);qv_daily=NaN.*ones(nlats_wus,nlons_wus,mlen);
            for dom=1:mlen
                qu_daily(:,:,dom)=squeeze(mean(qu(:,:,dom*4-3:dom*4),3));
                qv_daily(:,:,dom)=squeeze(mean(qv(:,:,dom*4-3:dom*4),3));
            end

            ivtmags(:,:,doy_mstart:doy_mend,y-(y1-1))=sqrt(qu_daily.^2+qv_daily.^2);
            ivtdirs(:,:,doy_mstart:doy_mend,y-(y1-1))=round2(winddirfromuandv(qu_daily,qv_daily),30);
            clear qu;clear qv;

            doy_mstart=doy_mstart+mlen;
        end
        disp(y);
    end
    save(strcat(figloc,'ivtarrays.mat'),'ivtmags','ivtdirs','-append');

    %Calculate percentiles for each day's values against a *fixed annual distn*
    %Runtime: 3 min
    ivtmags_pctiles=NaN.*ones(size(ivtmags));
    for i=1:nlats_wus
        for j=1:nlons_wus
            ptdata1d=reshape(squeeze(ivtmags(i,j,:,:)),[366*ny 1]);
            if sum(~isnan(ptdata1d))>100
                for y=1:ny
                    if rem(y+2000,4)==0;yl=366;else;yl=365;end
                    ivtmags_pctiles(i,j,1:yl,y)=invprctile(ptdata1d,squeeze(ivtmags(i,j,1:yl,y)));
                end
            end
        end
    end
    save(strcat(figloc,'ivtarrays.mat'),'ivtmags_pctiles','-append');
end

if definemonsoondaysbyivtdir==1
    exist ivtdirs;if ans==0;f=load(strcat(figloc,'ivtarrays.mat'));ivtmags=f.ivtmags;ivtdirs=f.ivtdirs;end

    %NAM "origin point": 31.7, -114.7
    %slope of line connecting this origin to a given point imposes a cutoff for IVT direction: 
        %IVTs that pass more southwesterly than this (outside of this 'monsoon domain') are non-monsoon
        %Also, only want to consider days with IVT > p75

    %Or, maybe more like: trace IVT backwards, and if that line intersects
    %Gulf of Calif (or lower Colorado River Valley), then monsoon, otherwise not

    for i=1:nlats_wus
        for j=1:nlons_wus
            mylat=lat2d_wus(i,j);mylon=lon2d_wus(i,j);
            p=polyfit([mylon -114.7],[mylat 31.7],1);%slopetoorigin=p(1);
            ewdist=abs(-114.7-mylon);nsdist=abs(31.7-mylat);angletoorigin=winddirfromuandv(ewdist,nsdist);

            for y=1:ny
                for d=1:366
                    if ~isnan(ivtdirs(i,j,d,y)) && ivtmags_pctiles(i,j,d,y)>75
                        thisivtdir=ivtdirs(i,j,d,y);
                    end
                end
            end
        end
    end

    %How similar is this result to that from the precip-based definition?
end

%Read results from Kyongsik (KS)'s implementation of SOM clustering
%Note: in figure, clusters are row-major (all of row 1, all of row 2, etc)
if definearmonsoondaysbysomcluster==1
    results=readtable(strcat(figloc,'ivt_som_clusters.csv'));
    yrres=results.year;
    dayres=DatetoDOY(results.month,results.day,results.year)';
    som_node=results.som_node_id;
    som_cluster=results.meta_cluster;
    som_gof=results.bmu_distance; %goodness of fit

    yrres2d=NaN.*ones(ny,366);dayres2d=NaN.*ones(ny,366);
    somnode2d=NaN.*ones(ny,366);somcluster2d=NaN.*ones(ny,366);somgof2d=NaN.*ones(ny,366);
    idx=1;
    for y=y1:y2
        if rem(y,4)==0;yl=366;else;yl=365;end
        yrres2d(y-y1+1,1:yl)=yrres(idx:idx+yl-1);
        dayres2d(y-y1+1,1:yl)=dayres(idx:idx+yl-1);
        somnode2d(y-y1+1,1:yl)=som_node(idx:idx+yl-1)+1; %so 1-25 instead of 0-24
        somcluster2d(y-y1+1,1:yl)=som_cluster(idx:idx+yl-1);
        somgof2d(y-y1+1,1:yl)=som_gof(idx:idx+yl-1);
        idx=idx+yl;
    end
    numnodes=max(som_node)+1;numclusters=max(som_cluster)+1;

    %Mean frequency of each node and cluster over the year
    somclustermeanfreq=NaN.*ones(numnodes,365);
    somclustermeanfreq_tmp=NaN.*ones(numnodes,730); %two years to avoid year-end truncation issues
    for c=1:numclusters
        clear tmp;
        for doy=1:365;tmp(doy)=sum(somcluster2d(:,doy)==c-1);end
        for doy=366:730;tmp(doy)=sum(somcluster2d(:,doy-365)==c-1);end

        somclustermeanfreq_tmp(c,:)=smooth(tmp,100);

        somclustermeanfreq(c,183:365)=somclustermeanfreq_tmp(c,183:365);
        somclustermeanfreq(c,1:182)=somclustermeanfreq_tmp(c,366:547);
    end

    somnodemeanfreq=NaN.*ones(numnodes,365);
    somnodemeanfreq_tmp=NaN.*ones(numnodes,730); %two years to avoid year-end truncation issues
    for c=1:numnodes
        clear tmp;
        for doy=1:365;tmp(doy)=sum(somnode2d(:,doy)==c);end
        for doy=366:730;tmp(doy)=sum(somnode2d(:,doy-365)==c);end
        somnodemeanfreq_tmp(c,:)=smooth(tmp,100);

        somnodemeanfreq(c,183:365)=somnodemeanfreq_tmp(c,183:365);
        somnodemeanfreq(c,1:182)=somnodemeanfreq_tmp(c,366:547);
    end
    

    colorset=varycolor_flexible(round2(numnodes/2,1,'ceil'),'classy rainbow');
    figure(22);clf;hold on;
    for n=1:round2(numnodes/2,1,'floor')
        plot(somnodemeanfreq(n,:),'color',colorset(n,:),'linewidth',2);
        t=text(0.99,1-0.025*n,strcat(['node ',num2str(n)]),'units','normalized');set(t,'color',colorset(n,:));
        xlim([0 365]);
    end
    set(gcf,'color','w');

    figure(23);clf;hold on;
    for n=round2(numnodes/2,1,'ceil'):numnodes
        plot(somnodemeanfreq(n,:),'color',colorset(n-round2(numnodes/2,1,'floor'),:),'linewidth',2);
        t=text(0.99,1-0.025*n,strcat(['node ',num2str(n)]),'units','normalized');
        set(t,'color',colorset(n-round2(numnodes/2,1,'floor'),:));
        xlim([0 365]);
    end
    set(gcf,'color','w');

    %For each node, a detailed view of when they occur
    %Nodes 1, 3, 7, 10, 14, and 15 best represent monsoon flavors
    figure(90);clf;imagescnan(somnode2d==10); %e.g. for node 10

    %Filter nodes for consistency -- keep only days that are part of
    %sequences where the same node persisted for >=2 days
    somnode2d_filt=NaN.*ones(ny,366);
    for y=1:ny
        curseq=0;
        for d=1:365
            if somnode2d(y,d)==somnode2d(y,d+1)
                somnode2d_filt(y,d)=somnode2d(y,d);curseq=1;
            elseif curseq==1 %end of a sequence
                somnode2d_filt(y,d)=somnode2d(y,d);curseq=0;
            else %still not part of a sequence
                curseq=0;
            end
        end
    end
    figure(91);clf;imagescnan(somnode2d_filt==10); %e.g. for node 10
    figure(92);clf;imagescnan(somnode2d_filt==1 | somnode2d_filt==3 | somnode2d_filt==7 | ...
        somnode2d_filt==10 | somnode2d_filt==14 | somnode2d_filt==15); %multiple nodes

    %Arrange 6 flavors into nice array
    %Also adjust so that nodes start with 1 instead of 0!!
    monsoonflavors_pure=somnode2d_filt';monsoonflavors_pure(1:151,:)=NaN;monsoonflavors_pure(274:366,:)=NaN;
    monsoonflavors_pure_onlysome=(monsoonflavors_pure==1 | monsoonflavors_pure==3 | monsoonflavors_pure==7 |...
        monsoonflavors_pure==10 | monsoonflavors_pure==14 | monsoonflavors_pure==15);
    save(strcat(figloc,'saved_days.mat'),'monsoonflavors_pure_onlysome','monsoonflavors_pure','-append');
end

%Define IVT magnitude anomalies vs 30-day running means at each gridcell
if computeivtanoms==1
    ivtmags_anoms=NaN.*ones(size(ivtmags));
    for i=1:nlats_wus
        for j=1:nlons_wus
            myivt=squeeze(ivtmags(i,j,:,:));

            for d=1:366
                if d<15
                    dprioryear=15-d;
                    tmp=cat(1,myivt(1:d+15,:),myivt(366-dprioryear:366,:));
                elseif d>350
                    dnextyear=d-350;
                    tmp=cat(1,myivt(1:dnextyear,:),myivt(d-15:366,:));
                else
                    tmp=myivt(d-14:d+15,:);
                end

                mymean=mean(mean(tmp,'omitnan'),'omitnan');
                ivtmags_anoms(i,j,d,:)=myivt(d,:)-mymean;
            end
        end
    end
    save(strcat(figloc,'ivtarrays.mat'),'ivtmags_anoms','-append');
end


%Define ARs and NAM by spectral decomposition of IVT-magnitude anomalies
%Restrict analysis to days with a positive IVT anomaly -- but we haven't yet determined what is driving that anomaly!
if applyivtfilter==1
    ivt_lf_fracbymon=NaN.*ones(nlats_wus,nlons_wus,12,5);ivt_lf_monfracalt=NaN.*ones(nlats_wus,nlons_wus,12,5);
    ivt_lf_bymon=NaN.*ones(nlats_wus,nlons_wus,12);ivt_hf_bymon=NaN.*ones(nlats_wus,nlons_wus,12);
    ivt_lf_fracalldays=NaN.*ones(nlats_wus,nlons_wus,366,ny);
    for i=1:nlats_wus
        for j=1:nlons_wus
            thisivt=reshape(squeeze(ivtmags_anoms(i,j,:,:)),[366*ny 1]);thisivt_posonly=thisivt;

            dayfilters=[5;7;10;15;20];
            for loop=1:5 %try 5, 7, 10, 15, and 20-day filters
                [ivt_lf,ivt_hf]=filter_lanczos(thisivt,dayfilters(loop));

                %Restrict to positive IVT anomalies
                bad=thisivt<0;ivt_lf(bad)=NaN;ivt_hf(bad)=NaN;thisivt_posonly(bad)=NaN;
    
                %What fraction of IVT is 'high' and 'low' frequency, by month?
                %Min and max contribs are 0 and 1, naturally
                ivt_lf_frac2d=reshape(ivt_lf./thisivt,[366 ny]);
                bad=ivt_lf_frac2d<0;ivt_lf_frac2d(bad)=0;bad=ivt_lf_frac2d>1;ivt_lf_frac2d(bad)=1;

                ivt_lf_2d=reshape(ivt_lf,[366 ny]);ivt_hf_2d=reshape(ivt_hf,[366 ny]);
                thisivt_posonly_2d=reshape(thisivt_posonly,[366 ny]);

                ivt_lf_fracalldays(i,j,:,:)=ivt_lf_frac2d;
    
                for mon=1:12
                    ivt_lf_fracbymon(i,j,mon,loop)=mean(mean(ivt_lf_frac2d(mon*30-29:mon*30,:),'omitnan'),'omitnan');
                    ivt_lf_bymon(i,j,mon)=mean(mean(ivt_lf_2d(mon*30-29:mon*30,:),'omitnan'),'omitnan');
                    ivt_hf_bymon(i,j,mon)=mean(mean(ivt_hf_2d(mon*30-29:mon*30,:),'omitnan'),'omitnan');
                    %ivt_lf_monfracalt(i,j,mon,loop)=ivt_lf_bymon(i,j,mon)./(ivt_lf_bymon(i,j,mon)+ivt_hf_bymon(i,j,mon)); %low-freq contrib, mass-weighted
                end
            end
        end
    end

    figure(60);clf;data={lat2d_wus;lon2d_wus;squeeze(1-ivt_lf_fracbymon(:,:,2,3))};
    vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';0.45;'underlaycaxismax';0.75;'mystepunderlay';0.05;...
        'underlaycolormap';colormaps('whitelightreddarkred','more','not');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
    datatype='custom';region='us-sw-small-alt2';
    plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
    figname='highfreqivtfrac_feb';curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;

    figure(61);clf;data={lat2d_wus;lon2d_wus;squeeze(1-ivt_lf_fracbymon(:,:,8,3))};
    vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';0.45;'underlaycaxismax';0.75;'mystepunderlay';0.05;...
        'underlaycolormap';colormaps('whitelightreddarkred','more','not');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
    datatype='custom';region='us-sw-small-alt2';
    plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
    figname='highfreqivtfrac_aug';curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;
end

%To define monsoon days, try overlaying several criteria:
%-JJAS only
%-dominant high-freq IVT variability on a day with IVT magnitude >p75
%IVT direction between ESE and W
%>2% annual precip on day, day before, or day after
if definemonsoondaysbyivtspectralandprecip==1
    monsoondays_new=NaN.*ones(size(ardays));
    ivtmagonly=NaN.*ones(size(ardays));ivtdironly=NaN.*ones(size(ardays));preciponly=NaN.*ones(size(ardays)); %only for troubleshooting
    altivtdefn=NaN.*ones(size(ardays));
    for i=1:nlats_wus
        for j=1:nlons_wus
            for d=152:273
                for y=1:ny
                    ivtmagreqtmet=0;ivtdirreqtmet=0;precipreqtmet=0;
                    ivt=ivt_lf_fracalldays;pr=summer2pctprecipdays;
                    
                    if 1-ivt(i,j,d,y)>0.5 && ivtmags_pctiles(i,j,d,y)>75
                        ivtmagreqtmet=1;
                    end

                    if ivtdirs(i,j,d,y)>=120 && ivtdirs(i,j,d,y)<=270
                        ivtdirreqtmet=1;
                    end
                    
                    if pr(i,j,d,y)==1 || pr(i,j,d-1,y)==1 || pr(i,j,d+1,y)==1
                        precipreqtmet=1;
                    end

                    if ivtmagreqtmet==1 && ivtdirreqtmet==1 && precipreqtmet==1
                        monsoondays_new(i,j,d,y)=1;
                    elseif ivtmagreqtmet==1
                        ivtmagonly(i,j,d,y)=1;
                    elseif ivtdirreqtmet==1
                        ivtdironly(i,j,d,y)=1;
                    elseif precipreqtmet==1
                        preciponly(i,j,d,y)=1;
                    end
                end
            end
        end
    end

    save(strcat(figloc,'saved_days.mat'),'monsoondays_new','-append');

    %figure(70);clf;tmp=sum(sum(monsoondays_new,4,'omitnan'),3,'omitnan');imagescnan(tmp);title('total monsoon days');colorbar;
    %figure(71);clf;tmp=sum(sum(ivtmagonly,4,'omitnan'),3,'omitnan');imagescnan(tmp);title('ivt mag only');colorbar;
    %figure(72);clf;tmp=squeeze(monsoondays_new(70,60,:,:));imagescnan(tmp);title('monsoon days near tucson');
    %figure(73);clf;tmp=sum(sum(monsoondays,4,'omitnan'),3,'omitnan');imagescnan(tmp);title('total monsoon days (old)');colorbar;
end

if definemonsoon_hybridapproach==1
    %Playing around with ways to define monsoon flavors that combine
        %above detailed loop for local monsoon activity with Kyongsik's SOM regional clustering of IVT
    monsoonflavors_hybrid=NaN.*ones(nlats_wus,nlons_wus,366,ny);
    topflavor=NaN.*ones(nlats_wus,nlons_wus);
    for i=1:101
        for j=1:101
            if lsmask(i,j)>=0.5
                for d=1:366
                    for y=1:ny
                        if monsoondays_new(i,j,d,y)==1 %a monsoon day -- but which flavor?
                            monsoonflavors_hybrid(i,j,d,y)=somnode2d(y,d);
                        end
                    end
                end
                %Top monsoon flavor at this point
                topflavor(i,j)=mode(reshape(monsoonflavors_hybrid(i,j,:,:),[366*ny 1]));
            end
        end
    end
    save(strcat(figloc,'saved_days.mat'),'monsoonflavors_hybrid','topflavor','-append');

    figure(836);clf;data={lat2d_wus;lon2d_wus;topflavor};
    vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';1;'underlaycaxismax';25;'mystepunderlay';1;...
        'underlaycolormap';colormaps('classy rainbow','more','pale');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
    datatype='custom';region='us-sw-small-alt2';
    plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
    figname='topmonsoonflavors';curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;


    %Empirical identification of important flavors:
    %those constituting >=5% of monsoon days within core study region (25-40N, 118-105W), excluding ocean
    rowf=41;rowl=101;colf=29;coll=81;
    allflavors_corereg=squeeze(monsoonflavors_hybrid(rowf:rowl,colf:coll,:,:));
    nummonsoondays_corereg=sum(sum(sum(sum(~isnan(allflavors_corereg)))));
    mypcts=NaN.*ones(25,1);
    for p=1:25
        mypcts(p)=sum(sum(sum(sum(allflavors_corereg==p))))./nummonsoondays_corereg;
    end

    %--> nodes 1, 8, 10, 14, 15, 16, 17, 22; also consider subjectively throwing in 3, 7

    %Alternative method: all nodes which are in the top 3 somewhere in the core region
    %Result: all but 9, 18, 19, 23
    %Overall not too useful of an approach though
    alttopnodes=[];
    for i=1:size(allflavors_corereg,1)
        for j=1:size(allflavors_corereg,2)
            flavorsthispt=squeeze(allflavors_corereg(i,j,:,:));
            topnodesthispt=NaN.*ones(25,2);
            for p=1:25
                topnodesthispt(p,1)=sum(sum(flavorsthispt==p));
                topnodesthispt(p,2)=p;
            end
            B=sortrows(topnodesthispt,1,'descend');
            for k=1:3
                if ~ismember(B(k,2),alttopnodes)
                    alttopnodes=[alttopnodes;B(k,2)];
                end
            end
        end
    end
    alttopnodes=sort(alttopnodes);
end

if readutci==1
    utci_alldays=NaN.*ones(nlats_wus,nlons_wus,366,ny);
    for y=y1:y2
        if rem(y,4)==0;ylen=366;else;ylen=365;end
        f=load(strcat(procmeteoarraysloc,'utci_era5_hourly_',num2str(y),'.mat'));
        utci_hourly=f.utci_hourly_era5;clear f;

        if y==y1
            lat1d=ncread(strcat(procmeteoarraysloc,'utci_era5_swnorthamerica_',num2str(y),'01.nc'),'lat');
            lon1d=ncread(strcat(procmeteoarraysloc,'utci_era5_swnorthamerica_',num2str(y),'01.nc'),'lon');
            [lat2d_105x161,lon2d_105x161]=latlon_2dfrom1d(lat1d,lon1d);
            lon2d_105x161=lon2d_105x161';lat2d_105x161=lat2d_105x161';
        end

        %Get daily maxes
        utci_daily=squeeze(max(utci_hourly,[],2));

        %Interpolate
        utci_interp=NaN.*ones(nlats_wus,nlons_wus,ylen);
        for d=1:ylen
            utci_interp(:,:,d)=interp2(lon2d_105x161,lat2d_105x161,squeeze(utci_daily(d,:,:)),lon2d_wus,lat2d_wus);
        end

        %Save to big array
        utci_alldays(:,:,1:ylen,y-(y1-1))=utci_interp;
    end

    %Calculate percentiles for each day against a *fixed annual distn*
    %Runtime: ~30 min
    utci_alldays_pctiles=NaN.*ones(size(utci_alldays));
    for i=1:nlats_wus
        for j=1:nlons_wus
            ptdata1d=reshape(squeeze(utci_alldays(i,j,:,:)),[366*ny 1]);
            if sum(~isnan(ptdata1d))>100
                for y=1:ny
                    if rem(y+2000,4)==0;yl=366;else;yl=365;end
                    %for d=1:366
                        utci_alldays_pctiles(i,j,1:yl,y)=invprctile(ptdata1d,squeeze(utci_alldays(i,j,1:yl,y)));
                    %end
                end
            end
        end
    end
    save(strcat(figloc,'utciarrays.mat'),'utci_alldays','utci_alldays_pctiles');
end


if readcalc_tdandhi==1
    td_alldays=NaN.*ones(nlats_wus,nlons_wus,366,ny);
    hi_alldays=NaN.*ones(nlats_wus,nlons_wus,366,ny);
    for y=y1:y2
        if rem(y,4)==0;ylen=366;else;ylen=365;end
        f=load(strcat(procmeteoarraysloc,'era5_ttd_',num2str(y),'.mat'));td=f.tddata;t=f.tdata;clear f;

        if y==y1
            lat1d=ncread(strcat(procmeteoarraysloc,'utci_era5_swnorthamerica_',num2str(y),'01.nc'),'lat');
            lon1d=ncread(strcat(procmeteoarraysloc,'utci_era5_swnorthamerica_',num2str(y),'01.nc'),'lon');
            [lat2d_105x161,lon2d_105x161]=latlon_2dfrom1d(lat1d,lon1d);
            lon2d_105x161=lon2d_105x161';lat2d_105x161=lat2d_105x161';
            nlat=length(lat1d);nlon=length(lon1d);
        end

        %Get daily maxes
        td_daily=NaN.*ones(ylen,nlat,nlon);t_daily=NaN.*ones(ylen,nlat,nlon);
        for d=1:ylen
            td_daily(d,:,:)=squeeze(max(td(d*24-23:d*24,:,:)));
            t_daily(d,:,:)=squeeze(max(t(d*24-23:d*24,:,:)));
        end
        clear td;clear t;

        %Interpolate
        td_interp=NaN.*ones(nlats_wus,nlons_wus,ylen);t_interp=NaN.*ones(nlats_wus,nlons_wus,ylen);
        for d=1:ylen
            td_interp(:,:,d)=interp2(lon2d_105x161,lat2d_105x161,squeeze(td_daily(d,:,:)),lon2d_wus,lat2d_wus);
            t_interp(:,:,d)=interp2(lon2d_105x161,lat2d_105x161,squeeze(t_daily(d,:,:)),lon2d_wus,lat2d_wus);
        end

        %Compute heat index
        hi_interp=5/9*(calcnwsheatindex(t_interp*9/5+32,calcrhfromTandTd(t_interp,td_interp))-32);

        %Save to big array
        td_alldays(:,:,1:ylen,y-(y1-1))=td_interp;
        hi_alldays(:,:,1:ylen,y-(y1-1))=hi_interp;

        disp(y);disp(clock);
    end
    clear t_interp;clear td_interp;clear hi_interp;

    %Calculate percentiles for each day against a *fixed annual distn*
    td_alldays_pctiles=NaN.*ones(size(td_alldays));hi_alldays_pctiles=NaN.*ones(size(td_alldays));
    for i=1:nlats_wus
        for j=1:nlons_wus
            %Td
            ptdata1d=reshape(squeeze(td_alldays(i,j,:,:)),[366*ny 1]);
            if sum(~isnan(ptdata1d))>100
                for y=1:ny
                    td_alldays_pctiles(i,j,:,y)=invprctile(ptdata1d,squeeze(td_alldays(i,j,:,y)));
                    %for d=1:366;td_alldays_pctiles(i,j,d,y)=invprctile_fast(ptdata1d,td_alldays(i,j,d,y));end
                end
            end

            %HI
            ptdata1d=reshape(squeeze(hi_alldays(i,j,:,:)),[366*ny 1]);
            if sum(~isnan(ptdata1d))>100
                for y=1:ny
                    hi_alldays_pctiles(i,j,:,y)=invprctile(ptdata1d,squeeze(hi_alldays(i,j,:,y)));
                    %for d=1:366;hi_alldays_pctiles(i,j,d,y)=invprctile_fast(ptdata1d,hi_alldays(i,j,d,y));end
                end
            end
        end
        if rem(i,20)==0;disp(i);end
    end
    save(strcat(figloc,'tdarrays.mat'),'td_alldays','td_alldays_pctiles');
    save(strcat(figloc,'hiarrays.mat'),'hi_alldays','hi_alldays_pctiles');
end



if computehourlytw==1
    for y=y1:y2
        for m=1:12
            if m<=9;zm='0';else;zm='';end
            t=ncread(strcat(hourlymeteodataloc,'t2m_',num2str(y),zm,num2str(m),'.nc'),'t2m')-273.15;
            td=ncread(strcat(hourlymeteodataloc,'td2m_',num2str(y),zm,num2str(m),'.nc'),'d2m')-273.15;
        end
    end
end


%Gridcell-specific humid-heat evaluation and assessment for AR/monsoon
%days, including different flavors
if defineassesshumidheatdays==1
    exist td_alldays_pctiles;if ans==0;f=load(strcat(figloc,'saved_arrays/tdarrays.mat'));td_alldays_pctiles=f.td_alldays_pctiles;clear f;end
    exist utci_alldays_pctiles;if ans==0;f=load(strcat(figloc,'saved_arrays/utciarrays.mat'));utci_alldays_pctiles=f.utci_alldays_pctiles;clear f;end

    if strcmp(definevia,'utci')
        hhpctiles=utci_alldays_pctiles;
    elseif strcmp(definevia,'td')
        hhpctiles=td_alldays_pctiles;
    end

    bigdays=cell(nlats_wus,nlons_wus);
    for i=1:nlats_wus
        for j=1:nlons_wus
            todaypctiles=NaN.*ones(ny,366);yesterdaypctiles=NaN.*ones(ny,366);
            for y=y1:y2
                relyr=y-(y1-1);
                if rem(y,4)==0;ylen=366;else;ylen=365;end
                if rem(y-1,4)==0;prevylen=366;else;prevylen=365;end
                for doy=1:ylen
                    todaypctiles(relyr,doy)=hhpctiles(i,j,doy,relyr);
                    if doy~=1
                        yesterdaypctiles(relyr,doy)=hhpctiles(i,j,doy-1,relyr);
                    elseif doy==1 && relyr>=2
                        yesterdaypctiles(relyr,doy)=hhpctiles(i,j,prevylen,relyr-1);
                    end

                end
            end
            todaypctiles_1d=reshape(todaypctiles,[ny*366 1]);
            yesterdaypctiles_1d=reshape(yesterdaypctiles,[ny*366 1]);

            %High complexity: days with largest sum for {pctile + (diff from prior day's pctile)}, also requiring today > p75
            %Low complexity: days > p95

            if sum(~isnan(todaypctiles_1d))>10
                %figure(6);clf;scatter(todaypctiles_1d,todaypctiles_1d-yesterdaypctiles_1d);
                %evalarr_1d=todaypctiles_1d+todaypctiles_1d-yesterdaypctiles_1d;[mymax,mymaxloc]=max(trythis);
                %evalarr_2d_alldays=todaypctiles+todaypctiles-yesterdaypctiles;
                evalarr_2d_hotdays=NaN.*ones(ny,366);
                for y=1:ny
                    for d=1:366
                        if strcmp(complexity,'high')
                            if ~isnan(todaypctiles(y,d)) && todaypctiles(y,d)>=75
                                evalarr_2d_hotdays(y,d)=todaypctiles(y,d)+todaypctiles(y,d)-yesterdaypctiles(y,d);
                            end
                        elseif strcmp(complexity,'low')
                            if ~isnan(todaypctiles(y,d)) && todaypctiles(y,d)>=90
                                evalarr_2d_hotdays(y,d)=todaypctiles(y,d);
                            end
                        end
                    end
                end
                %[rowofmax,colofmax]=find(abs(evalarr_2d-max(max(evalarr_2d)))<0.01)
    
                %Get top 10% of days within JJAS according to current definition
                fracnonnandaysjjas=sum(sum(~isnan(evalarr_2d_hotdays(:,153:273))))/(ny*121);
                adjfactor=0.1*(fracnonnandaysjjas+1);quantle=1-0.1*(1+adjfactor);
                biggestdaycutoff=quantile(reshape(evalarr_2d_hotdays(:,153:273),[ny*121 1]),quantle);
                bdc=0;
                for y=1:ny
                    for d=1:366
                        if evalarr_2d_hotdays(y,d)>=biggestdaycutoff
                            bdc=bdc+1;bigdays{i,j}(bdc,1:2)=[y d];
                        end
                    end
                end
                %plot(todaypctiles(23,:))
            end
        end
    end
    clear hhpctiles;

    %Convert bigdays to a new array (bighhdays) with the same array dimensions as all the others
    bighhdays=zeros(size(ardays));
    for i=1:nlats_wus
        for j=1:nlons_wus
            tmp=bigdays{i,j};
            for d=1:366
                for y=1:ny
                    foundit=0;
                    for row=1:length(tmp)
                        if tmp(row,1)==y && tmp(row,2)==d
                            foundit=1;
                        end
                    end
                    if foundit==1;bighhdays(i,j,d,y)=1;end
                end
            end
        end
    end
    save(strcat(figloc,'saved_arrays/humidheatarrays.mat'),'bighhdays');


    %Calculate the monsoon flavor with a. highest number of HH days and b. highest relative risk of HH at each gridpt (2 min)
    sum_byflavor=zeros(nlats_wus,nlons_wus,25);
    for i=1:nlats_wus
        for j=1:nlons_wus
            for k=1:366
                for n=1:ny
                    if bighhdays(i,j,k,n)==1
                        thisflavor=monsoonflavors_hybrid(i,j,k,n);
                        if ~isnan(thisflavor)
                            sum_byflavor(i,j,thisflavor)=sum_byflavor(i,j,thisflavor)+1;
                        end
                    end
                end
            end
            for c=1:25
                totalflavordaysbygridpt(i,j,c)=sum(sum(monsoonflavors_hybrid(i,j,:,:)==c,'omitnan'),'omitnan');
            end
        end
    end
    hhdaysperflavor_ratio=NaN.*ones(nlats_wus,nlons_wus,25);
    for c=1:25
        hhdaysperflavor_ratio(:,:,c)=sum_byflavor(:,:,c)./totalflavordaysbygridpt(:,:,c);
        for i=1:101
            for j=1:101
                if totalflavordaysbygridpt(i,j,c)<=5 || isnan(totalflavordaysbygridpt(i,j,c))
                    hhdaysperflavor_ratio(i,j,c)=NaN;
                end
            end
        end
    end
    for i=1:nlats_wus
        for j=1:nlons_wus
            [mymax,mymaxloc]=max(hhdaysperflavor_ratio(i,j,:));
            hhdaysperflavor_ratio_max(i,j)=mymaxloc;
        end
    end

    figure(1);clf;data={lat2d_wus;lon2d_wus;double(hhdaysperflavor_ratio_max==1)};
    vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';0;'underlaycaxismax';1;'mystepunderlay';0.5;...
        'underlaycolormap';colormaps('whitelightreddarkred','more','not');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
    datatype='custom';region='us-sw-small-alt2';
    plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
    figname='tmp1';curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;

    figure(5);clf;data={lat2d_wus;lon2d_wus;double(hhdaysperflavor_ratio_max==5)};
    vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';0;'underlaycaxismax';1;'mystepunderlay';0.5;...
        'underlaycolormap';colormaps('whitelightreddarkred','more','not');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
    datatype='custom';region='us-sw-small-alt2';
    plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
    figname='tmp5';curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;

    figure(15);clf;data={lat2d_wus;lon2d_wus;double(hhdaysperflavor_ratio_max==15)};
    vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';0;'underlaycaxismax';1;'mystepunderlay';0.5;...
        'underlaycolormap';colormaps('whitelightreddarkred','more','not');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
    datatype='custom';region='us-sw-small-alt2';
    plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
    figname='tmp15';curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;

    figure(22);clf;data={lat2d_wus;lon2d_wus;double(hhdaysperflavor_ratio_max==22)};
    vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';0;'underlaycaxismax';1;'mystepunderlay';0.5;...
        'underlaycolormap';colormaps('whitelightreddarkred','more','not');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
    datatype='custom';region='us-sw-small-alt2';
    plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
    figname='tmp22';curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;


    exist ivtdirs;if ans==0;f=load(strcat(figloc,'ivtarrays.mat'));ivtmags=f.ivtmags;ivtdirs=f.ivtdirs;end


    if makefigs==1
        %Map mean IVT direction on these humid-heat days
        meanivtdir_bigdays=NaN.*ones(nlats_wus,nlons_wus);
        for i=1:nlats_wus
            for j=1:nlons_wus
                thesedays=bigdays{i,j};
                c=0;dirarr=[];
                for k=1:length(thesedays)
                    c=c+1;
                    dirarr(c)=ivtdirs(i,j,thesedays(k,2),thesedays(k,1));
                end
                meandir=meanangle(dirarr,[0 360],2);
                if ~isnan(meandir);meanivtdir_bigdays(i,j)=meandir;end
            end
        end
        figure(55);clf;data={lat2d_wus;lon2d_wus;meanivtdir_bigdays};
        vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';0;'underlaycaxismax';360;'mystepunderlay';10;...
            'underlaycolormap';colormaps('darkwrappedrainbow','more','not');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
        datatype='custom';region='us-sw-small-alt2';
        plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
        figname=strcat('meanivtdir_hhdays_by',definevia,'_',complexity);curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;
    
        %What fraction of these humid-heat days are ARs vs monsoon vs neither?
        %Allow AR/monsoon to be either co-occurring or 1 day beforehand
        arfrac_hhdays=NaN.*ones(nlats_wus,nlons_wus);
        monsoonfrac_hhdays=NaN.*ones(nlats_wus,nlons_wus);monsoonflavorfrac_hhdays=NaN.*ones(6,nlats_wus,nlons_wus);
        for i=1:nlats_wus
            for j=1:nlons_wus
                thesedays=bigdays{i,j};
                arsum=0;monsoonsum=0;
                monsoonflavorsum=zeros(6,1); %for each of the 6 monsoon flavors (see definearmonsoondaysbysomcluster loop)
                for k=1:length(thesedays) %iterate through humid-heat days
                    d=thesedays(k,2);y=thesedays(k,1);
                    if ardays(i,j,d,y)==1 || ardays(i,j,max(d-1,1),y)==1;arsum=arsum+1;end

                    %For monsoon days, the main way
                    %if monsoondays_new(i,j,d,y)==1 || monsoondays_new(i,j,max(d-1,1),y)==1;monsoonsum=monsoonsum+1;end
                    
                    %...and the new way
                    if monsoonarr(d,y)==1 || monsoonarr(max(d-1,1),y)==1 %node 1
                        monsoonflavorsum(1)=monsoonflavorsum(1)+1;monsoonsum=monsoonsum+1;
                    elseif monsoonarr(d,y)==3 || monsoonarr(max(d-1,1),y)==3 %node 3
                        monsoonflavorsum(2)=monsoonflavorsum(2)+1;monsoonsum=monsoonsum+1;
                    elseif monsoonarr(d,y)==7 || monsoonarr(max(d-1,1),y)==7 %node 7
                        monsoonflavorsum(3)=monsoonflavorsum(3)+1;monsoonsum=monsoonsum+1;
                    elseif monsoonarr(d,y)==10 || monsoonarr(max(d-1,1),y)==10 %node 10
                        monsoonflavorsum(4)=monsoonflavorsum(4)+1;monsoonsum=monsoonsum+1;
                    elseif monsoonarr(d,y)==14 || monsoonarr(max(d-1,1),y)==14 %node 14
                        monsoonflavorsum(5)=monsoonflavorsum(5)+1;monsoonsum=monsoonsum+1;
                    elseif monsoonarr(d,y)==15 || monsoonarr(max(d-1,1),y)==15 %node 15
                        monsoonflavorsum(6)=monsoonflavorsum(6)+1;monsoonsum=monsoonsum+1;
                    end
                end
                arfrac_hhdays(i,j)=arsum/length(thesedays);
                monsoonfrac_hhdays(i,j)=monsoonsum/length(thesedays);
                for f=1:6;monsoonflavorfrac_hhdays(f,i,j)=monsoonflavorsum(f)/length(thesedays);end
            end
        end
        figure(56);clf;data={lat2d_wus;lon2d_wus;arfrac_hhdays};
        vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';0;'underlaycaxismax';0.5;'mystepunderlay';0.05;...
            'underlaycolormap';colormaps('whitelightbluedarkblue','more','not');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
        datatype='custom';region='us-sw-small-alt2';
        plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
        figname=strcat('arfrac_hhdays_by',definevia,'_',complexity);curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;
    
        figure(57);clf;data={lat2d_wus;lon2d_wus;monsoonfrac_hhdays};
        vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';0;'underlaycaxismax';0.5;'mystepunderlay';0.05;...
            'underlaycolormap';colormaps('whitelightorangedarkorange','more','not');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
        datatype='custom';region='us-sw-small-alt2';
        plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
        figname=strcat('monsoonfrac_hhdays_by',definevia,'_',complexity);curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;
    end
end


if mapivt_aranddmonsoondays==1
    ivtmags_ardays=cell(nlats_wus,nlons_wus);ivtmags_monsoondays=cell(nlats_wus,nlons_wus);
    meanivtmags_ardays=NaN.*ones(nlats_wus,nlons_wus);meanivtmags_monsoondays=NaN.*ones(nlats_wus,nlons_wus);
    ivtdirs_ardays=cell(nlats_wus,nlons_wus);ivtdirs_monsoondays=cell(nlats_wus,nlons_wus);
    meanivtdirs_ardays=NaN.*ones(nlats_wus,nlons_wus);meanivtdirs_monsoondays=NaN.*ones(nlats_wus,nlons_wus);
    for i=1:nlats_wus
        for j=1:nlons_wus
            arc=0;monsoonc=0;
            for y=1:ny
                for d=1:366
                    if ardays(i,j,d,y)==1
                        arc=arc+1;
                        ivtmags_ardays{i,j}(arc)=ivtmags_pctiles(i,j,d,y);
                        ivtdirs_ardays{i,j}(arc)=ivtdirs(i,j,d,y);
                    end

                    if monsoondays_new(i,j,d,y)==1
                        monsoonc=monsoonc+1;
                        ivtmags_monsoondays{i,j}(monsoonc)=ivtmags_pctiles(i,j,d,y);
                        ivtdirs_monsoondays{i,j}(monsoonc)=ivtdirs(i,j,d,y);
                    end
                end
            end
            meanivtmags_ardays(i,j)=mean(ivtmags_ardays{i,j},'omitnan');
            meanivtmags_monsoondays(i,j)=mean(ivtmags_monsoondays{i,j},'omitnan');
            if ~isempty(ivtdirs_ardays{i,j}');meanivtdirs_ardays(i,j)=meanangle(ivtdirs_ardays{i,j}',[0 360],1);end
            if ~isempty(ivtdirs_monsoondays{i,j}');meanivtdirs_monsoondays(i,j)=meanangle(ivtdirs_monsoondays{i,j}',[0 360],1);end
        end
    end


    figure(200);clf;data={lat2d_wus;lon2d_wus;meanivtdirs_ardays};
    vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';0;'underlaycaxismax';360;'mystepunderlay';10;...
        'underlaycolormap';colormaps('darkwrappedrainbow','more','not');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
    datatype='custom';region='us-sw-small-alt2';
    plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
    figname=strcat('meanivtdir_ardays_by',definevia,'_',complexity);curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;

    figure(200);clf;data={lat2d_wus;lon2d_wus;meanivtdirs_monsoondays};
    vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';0;'underlaycaxismax';360;'mystepunderlay';10;...
        'underlaycolormap';colormaps('darkwrappedrainbow','more','not');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
    datatype='custom';region='us-sw-small-alt2';
    plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
    figname=strcat('meanivtdir_monsoondays_by',definevia,'_',complexity);curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;

    figure(200);clf;data={lat2d_wus;lon2d_wus;meanivtmags_ardays};
    vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';40;'underlaycaxismax';100;'mystepunderlay';5;...
        'underlaycolormap';colormaps('whitelightbluedarkblue','more','not');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
    datatype='custom';region='us-sw-small-alt2';
    plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
    figname=strcat('meanivtpctile_ardays_by',definevia,'_',complexity);curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;

    figure(200);clf;data={lat2d_wus;lon2d_wus;meanivtmags_monsoondays};
    vararginnew={'datatounderlay';data;'overlaynow';0;'underlaycaxismin';40;'underlaycaxismax';100;'mystepunderlay';5;...
        'underlaycolormap';colormaps('whitelightbluedarkblue','more','not');'conttoplot';'North America';'nonewfig';1;'nanstransparent';1};
    datatype='custom';region='us-sw-small-alt2';
    plotModelData(data,region,vararginnew,datatype);set(gcf,'color','w');
    figname=strcat('meanivtpctile_monsoondays_by',definevia,'_',complexity);curpart=1;highqualityfiguresetup;curpart=2;highqualityfiguresetup;
end


if savedataforserverupload==1
    %Save data for IVT dirs and magnitude anomalies
    %Before: saved JJAS data (DOY 152-273)
    %Due to odd permissions errors, create netcdf files in home directory and then move to figloc
    myfname=strcat('/Users/craymond/ivtdirs.nc');
    nccreate(myfname,'ivtdirs','Dimensions',{'lon',nlons_wus,'lat',nlats_wus,'time',ny*366});
    ivtdirs_3d=reshape(ivtdirs(:,:,:,:),[nlats_wus nlons_wus ny*366]);
    ncwrite(myfname,'ivtdirs',ivtdirs_3d);

    nccreate(myfname,'latitude','Dimensions',{'lon',nlons_wus,'lat',nlats_wus},'DeflateLevel',8,'DataType','single');
    ncwrite(myfname,'latitude',lat2d_wus');
    nccreate(myfname,'longitude','Dimensions',{'lon',nlons_wus,'lat',nlats_wus},'DeflateLevel',8,'DataType','single');
    ncwrite(myfname,'longitude',lon2d_wus');


    myfname=strcat('/Users/craymond/ivtmaganoms.nc');
    nccreate(myfname,'ivtmaganoms','Dimensions',{'lon',nlons_wus,'lat',nlats_wus,'time',ny*366});
    ivtmaganoms_3d=reshape(ivtmags_anoms(:,:,:,:),[nlats_wus nlons_wus ny*366]);
    ncwrite(myfname,'ivtmaganoms',ivtmaganoms_3d);

    nccreate(myfname,'latitude','Dimensions',{'lon',nlons_wus,'lat',nlats_wus},'DeflateLevel',8,'DataType','single');
    ncwrite(myfname,'latitude',lat2d_wus');
    nccreate(myfname,'longitude','Dimensions',{'lon',nlons_wus,'lat',nlats_wus},'DeflateLevel',8,'DataType','single');
    ncwrite(myfname,'longitude',lon2d_wus');
end




if trysomethingnew==1
    %Define by extreme HI or extreme Td -- plot both
    hiprob={};tdprob={};prprob={};moprob={};mf1prob={};mf15prob={};mf22prob={};
    regloopbinary=zeros(2,nlats_wus,nlons_wus);
    for varloop=1:2
        if varloop==1;defarr=hi_alldays_pctiles;elseif varloop==2;defarr=td_alldays_pctiles;end

        for regloop=1:2
            if regloop==1
                maxlat=37;minlat=34;maxlon=-107.5;minlon=-114;
            elseif regloop==2
                maxlat=36;minlat=30;maxlon=-103.5;minlon=-107.5;
            elseif regloop==3
            end
            c=0;
            hiarr=zeros(1,11);tdarr=zeros(1,11);prarr=zeros(1,11);moarr=zeros(1,11);
            mfarr=zeros(1,11);
            for i=1:nlats_wus
                for j=1:nlons_wus
                    if lat2d_wus(i,j)<=maxlat && lat2d_wus(i,j)>=minlat && lon2d_wus(i,j)<=maxlon && lon2d_wus(i,j)>=minlon %for hybrid flavor 1
                        regloopbinary(regloop,i,j)=1;
                        for y=1:23
                            for doy=1:366
                                if defarr(i,j,doy,y)>=95 && doy>=6 && doy<=360
                                    c=c+1;
                                    hiarr(c,:)=hi_alldays_pctiles(i,j,doy-5:doy+5,y);
                                    tdarr(c,:)=td_alldays_pctiles(i,j,doy-5:doy+5,y);
                                    prarr(c,:)=precip_daily_allyears(i,j,doy-5:doy+5,y);
                                    moarr(c,:)=monsoondays_new(i,j,doy-5:doy+5,y);
                                    mfarr(c,:)=monsoonflavors_hybrid(i,j,doy-5:doy+5,y);
                                end
                            end
                        end
                    end
                end
            end
        
            hiprob{varloop,regloop}=sum(hiarr>=95)/c; %chance of extreme humid heat
            tdprob{varloop,regloop}=sum(tdarr>=95)/c; %chance of extreme dewpoint
            prprob{varloop,regloop}=sum(prarr>=0.001)/c; %chance of precip >1 mm
            moprob{varloop,regloop}=sum(moarr==1)/c; %chance of monsoon activity (undifferentiated)
            mf1prob{varloop,regloop}=sum(mfarr==1)/c; %chance of monsoon flavor 1
            mf15prob{varloop,regloop}=sum(mfarr==15)/c; %chance of monsoon flavor 15
            mf22prob{varloop,regloop}=sum(mfarr==22)/c; %chance of monsoon flavor 22
        end

    end

    %Overall prob of mf1,15,22 in each reg
    mo_reg1=sum(sum(sum(sum(monsoondays_new(53:65,45:71,153:273,:)==1,'omitnan'),'omitnan'),'omitnan'),'omitnan')./(13*27*121*23);
    mf1_reg1=sum(sum(sum(sum(monsoonflavors_hybrid(53:65,45:71,153:273,:)==1,'omitnan'),'omitnan'),'omitnan'),'omitnan')./(13*27*121*23);
    mf15_reg1=sum(sum(sum(sum(monsoonflavors_hybrid(53:65,45:71,153:273,:)==15,'omitnan'),'omitnan'),'omitnan'),'omitnan')./(13*27*121*23);
    mf22_reg1=sum(sum(sum(sum(monsoonflavors_hybrid(53:65,45:71,153:273,:)==22,'omitnan'),'omitnan'),'omitnan'),'omitnan')./(13*27*121*23);

    mo_reg2=sum(sum(sum(sum(monsoondays_new(57:81,71:87,153:273,:)==1,'omitnan'),'omitnan'),'omitnan'),'omitnan')./(13*27*121*23);
    mf1_reg2=sum(sum(sum(sum(monsoonflavors_hybrid(57:81,71:87,153:273,:)==1,'omitnan'),'omitnan'),'omitnan'),'omitnan')./(25*17*121*23);
    mf15_reg2=sum(sum(sum(sum(monsoonflavors_hybrid(57:81,71:87,153:273,:)==15,'omitnan'),'omitnan'),'omitnan'),'omitnan')./(25*17*121*23);
    mf22_reg2=sum(sum(sum(sum(monsoonflavors_hybrid(57:81,71:87,153:273,:)==22,'omitnan'),'omitnan'),'omitnan'),'omitnan')./(25*17*121*23);


    figure(800);clf;
    subplot(4,2,1);hold on;
    plot(hiprob{1,1},'r','linewidth',2);plot(tdprob{1,1},'color',colors('medium green'),'linewidth',2);
    plot(prprob{1,1},'color',colors('medium blue'),'linewidth',2);
    set(gca,'position',[0.05 0.75 0.4 0.23]);

    subplot(100,100,10000);hold on;
    plot(moprob{1,1}./mo_reg1,'color',colors('black'),'linewidth',2);
    plot(mf1prob{1,1}./mf1_reg1,'color',colors('pink'),'linewidth',1.5);
    plot(mf15prob{1,1}./mf15_reg1,'color',colors('purple'),'linewidth',1.5);
    plot(mf22prob{1,1}./mf22_reg1,'color',colors('teal'),'linewidth',1.5);
    set(gca,'position',[0.05 0.54 0.4 0.15]);


    subplot(100,100,10000);hold on;
    plot(hiprob{2,1},'r','linewidth',2);plot(tdprob{2,1},'color',colors('medium green'),'linewidth',2);
    plot(prprob{2,1},'color',colors('medium blue'),'linewidth',2);
    set(gca,'position',[0.05 0.25 0.4 0.23]);

    subplot(100,100,10000);hold on;
    plot(moprob{2,1}./mo_reg1,'color',colors('black'),'linewidth',2);
    plot(mf1prob{2,1}./mf1_reg1,'color',colors('pink'),'linewidth',1.5);
    plot(mf15prob{2,1}./mf15_reg1,'color',colors('purple'),'linewidth',1.5);
    plot(mf22prob{2,1}./mf22_reg1,'color',colors('teal'),'linewidth',1.5);
    set(gca,'position',[0.05 0.04 0.4 0.15]);


    subplot(100,100,10000);hold on;
    plot(hiprob{1,2},'r','linewidth',2);plot(tdprob{1,2},'color',colors('medium green'),'linewidth',2);
    plot(prprob{1,2},'color',colors('medium blue'),'linewidth',2);
    set(gca,'position',[0.55 0.75 0.4 0.23]);

    subplot(100,100,10000);hold on;
    plot(moprob{1,2}./mo_reg2,'color',colors('black'),'linewidth',2);
    plot(mf1prob{1,2}./mf1_reg2,'color',colors('pink'),'linewidth',1.5);
    plot(mf15prob{1,2}./mf15_reg2,'color',colors('purple'),'linewidth',1.5);
    plot(mf22prob{1,2}./mf22_reg2,'color',colors('teal'),'linewidth',1.5);
    set(gca,'position',[0.55 0.54 0.4 0.15]);


    subplot(100,100,10000);hold on;
    plot(hiprob{2,2},'r','linewidth',2);plot(tdprob{2,2},'color',colors('medium green'),'linewidth',2);
    plot(prprob{2,2},'color',colors('medium blue'),'linewidth',2);
    set(gca,'position',[0.55 0.25 0.4 0.23]);

    subplot(100,100,10000);hold on;
    plot(moprob{2,2}./mo_reg2,'color',colors('black'),'linewidth',2);
    plot(mf1prob{2,2}./mf1_reg2,'color',colors('pink'),'linewidth',1.5);
    plot(mf15prob{2,2}./mf15_reg2,'color',colors('purple'),'linewidth',1.5);
    plot(mf22prob{2,2}./mf22_reg2,'color',colors('teal'),'linewidth',1.5);
    set(gca,'position',[0.55 0.04 0.4 0.15]);

    set(gcf,'color','w');
end