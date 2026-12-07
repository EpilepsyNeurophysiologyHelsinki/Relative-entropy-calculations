function Result = Relative_entropy_calculations(data_x,data_y,PDE)
%% This a function to calculate relative entropy 
%% PDE = probability distribution estimators
%% Choosing alternative option for measuring propability distribution
switch PDE
    case "10_Bin_PD" % 10-bin histogram
        p_x = histcounts(data_x,10,'Normalization','probability')
        p_y = histcounts(data_y,10,'Normalization','probability')
    case "100_Bin_PD" % 100-bin histogram
        p_x = histcounts(data_x,100,'Normalization','probability')
        p_y = histcounts(data_y,100,'Normalization','probability')
    case "KSD_PD" % Kernel distribution estimators
        [p_x,~] = ksdensity(data_x,'NumPoints',100);
        p_x = p_x./sum(p_x);
        [p_y,~] = ksdensity(data_y,'NumPoints',100);
        p_y = p_y./sum(p_y);
end
%% calculating REN variants
REN_x = sum(p_x.*(log2(p_x)-log2(p_y)),'omitnan');
REN_y = sum(p_y.*(log2(p_y)-log2(p_x)),'omitnan'); 
% Making sure the REN aren't infinte
if ~isfinite(REN_x)
    REN_x = 0;
end
if ~isfinite(REN_y)
    REN_y = 0;
end
% Direction dependent REN
Result(1,1) = max(REN_x, REN_y);
% Absolute difference REN
Result(2,1) = REN_x-REN_y;
% Jeffrey's divergence
Result(3,1) = (REN_x+REN_y)/2;
% Jensen-Shannon divergence
p_m = (p_x + p_y)./2;
Result(4,1) = (sum(p_x.*(log2(p_x)-log2(p_m)),'omitnan') + sum(p_y.*(log2(p_y)-log2(p_m)),'omitnan'))/2;
end
