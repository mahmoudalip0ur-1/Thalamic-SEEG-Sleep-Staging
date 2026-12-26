function [postprob, ch_gr] = sleepseeg_score(feature, night, version, modelDir)
% SLEEPSEEG_SCORE Pretrained SleepSEEG channel models applied to SleepSEEG features.
% feature: channels x epochs x 24, night: logical normalization window, version: "BEA" or "EEA".
% postprob: channels x epochs x 7. Requires SleepSEEG_models.mat in modelDir.
% Scoring code taken unchanged from SleepSEEG (N. von Ellenrieder, doi:10.5281/zenodo.15065944,
% CC BY 4.0) and wrapped as a function that takes precomputed features.
Nfeat = size(feature, 3); Nch = size(feature, 1);
night = logical(night(:))';
[x,y]=find(sum(isnan(feature)|isinf(feature),3)>0);
for ii=1:length(x), feature(x(ii),y(ii),:)=NaN; end
featfeat=zeros(Nfeat,Nch);
for nch=1:Nch
    for nf=1:Nfeat
        f=feature(nch,:,nf); in=isnan(f); f(in)=[]; f=f-movmean(f,10);
        fs=sort(f); m=fs(round([.25 .75]*size(fs,2)));
        del=isnan(feature(nch,:,nf));
        del(~in)=f<m(1)-2.5*(m(2)-m(1))|f>m(2)+2.5*(m(2)-m(1))|isnan(f);
        feature(nch,del,nf)=NaN;
        f=feature(nch,:,nf); ff=f; in=isnan(ff); ff(in)=[]; ff=movmean(ff,3); f(~in)=ff;
        if any(f), f=(f-nanmean(f(night)))./nanstd(f(night)); end %#ok<NANMEAN,NANSTD>
        feature(nch,:,nf)=f;
        f=feature(nch,night,nf); in=isnan(f); f(in)=[]; fm=movmean(f,10); f=norm(f);
        if f, featfeat(nf,nch)=norm(fm)/norm(f); end
    end
end
featfeat=featfeat';
load(fullfile(modelDir, 'SleepSEEG_models.mat'), 'Model_EEA', 'Model_BEA', 'GC_EEA', 'GC_BEA');
if strcmp(version,'EEA'), Model=Model_EEA; GC=GC_EEA; else, Model=Model_BEA; GC=GC_BEA; end
ch_gr=zeros(Nch,1); Ng=size(Model,1); Np=size(feature,2);
for nc=1:Nch, [~,ch_gr(nc)]=min(sum((repmat(featfeat(nc,:),Ng,1)-GC).^2,2)); end
postprob=zeros([Nch Np 7]);
for gc=1:Ng
    ik=ch_gr==gc;
    if nnz(ik)>0
        fe=reshape(feature(ik,:,:),nnz(ik)*Np,Nfeat); del=sum(isnan(fe),2)==Nfeat;
        prob=zeros(nnz(ik)*Np,7)+NaN;
        [~,p]=predict(Model{gc,1},fe(~del,:)); prob(~del,1:4)=p;
        [~,p]=predict(Model{gc,2},fe(~del,:)); prob(~del,5)=p(:,1);
        [~,p]=predict(Model{gc,3},fe(~del,:)); prob(~del,6)=p(:,1);
        [~,p]=predict(Model{gc,4},fe(~del,:)); prob(~del,7)=p(:,1);
        postprob(ik,:,:)=reshape(prob,[nnz(ik),Np,7]);
    end
end
end
