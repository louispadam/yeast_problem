function return_data = conv_clus_crit(target,pers)

    return_data = @(d,t,s,n) conv_clus_crit_aux(d{n},s,...
                                                target,pers);
    
end

function [conv,cs] = conv_clus_crit_aux(d,cs,target,pers)

    [~,mc] = max(d);
    if mc == target
        cs = cs + 1;
    else
        cs = 0;
    end
    if cs == pers
        conv = 1;
    else
        conv = 0;
    end

end