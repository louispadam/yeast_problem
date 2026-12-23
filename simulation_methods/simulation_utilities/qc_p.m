function return_data = qc_p(num_par,modes)

    mass = ones([1,num_par])/num_par;
    return_data = @(z) abs(quantify_clustering([z;mass],"Modes",modes));

end