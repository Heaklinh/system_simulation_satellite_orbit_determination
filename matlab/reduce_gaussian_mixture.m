function components = reduce_gaussian_mixture(components,maxComponents,threshold)
% REDUCE_GAUSSIAN_MIXTURE Prune low-weight components and merge nearest pair.
    if isempty(components), error('Empty mixture.'); end
    w = [components.weight];
    keep = w >= threshold;
    if ~any(keep), [~,idx]=max(w); keep(idx)=true; end
    components = components(keep);
    components = normalize_weights(components);

    while numel(components) > maxComponents
        best = Inf; pair = [1 2];
        for i = 1:numel(components)-1
            for j = i+1:numel(components)
                d = components(i).mean-components(j).mean;
                P = components(i).cov+components(j).cov+1e-10*eye(6);
                distance = d.'*(P\d);
                if distance < best, best=distance; pair=[i j]; end
            end
        end
        i=pair(1); j=pair(2);
        a=components(i); b=components(j);
        wsum=a.weight+b.weight;
        m=(a.weight*a.mean+b.weight*b.mean)/wsum;
        da=a.mean-m; db=b.mean-m;
        P=(a.weight*(a.cov+da*da.')+b.weight*(b.cov+db*db.'))/wsum;
        components(i)=struct('mean',m,'cov',0.5*(P+P.'),'weight',wsum);
        components(j)=[];
        components=normalize_weights(components);
    end
    components=normalize_weights(components);
end

function components = normalize_weights(components)
    w=max([components.weight],0);
    if sum(w)<=0, error('Mixture weights sum to zero.'); end
    w=w/sum(w);
    for j=1:numel(components), components(j).weight=w(j); end
end
