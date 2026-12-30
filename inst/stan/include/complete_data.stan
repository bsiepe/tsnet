  // Y with its missing cells replaced by the parameters Y_mis. cell i is
  // variable mis_k[i] at time point mis_t[i]
  array[] vector complete_data(data array[] vector Y, vector Y_mis,
                               data array[] int mis_t,
                               data array[] int mis_k) {
    array[size(Y)] vector[num_elements(Y[1])] Y_full = Y;
    for (i in 1:num_elements(Y_mis)) {
      Y_full[mis_t[i], mis_k[i]] = Y_mis[i];
    }
    return Y_full;
  }
