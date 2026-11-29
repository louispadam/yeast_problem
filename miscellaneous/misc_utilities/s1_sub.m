function return_data = s1_sub(x,y)
    d_r = x-y.';
    return_data = ((d_r < -1/2) - (d_r > 1/2)) + d_r;
end