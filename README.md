g4 girato con 5m di distanza
quella ottima sembra 1.5-2m
c'è una riconversione hardcodata nel codice che raggruppa le particelle
fixare

questo taglio (rms>2), assieme a nChargedMerded <=1, fa diventare S/B ~1 con 100% efficienza sul segnale
poi successivamente serve: clustering, massa invariante e faranno il resto


 tree->SetAlias("rms", "sqrt(Sum$(CumulativeHits_E*(pow((CumulativeHits_ix+0.5)*2.2-Sum$(CumulativeHits_E*(CumulativeHits_ix+0.5)*2.2)/Sum$(CumulativeHits_E),2)+pow((CumulativeHits_iy+0.5)*2.2-Sum$(CumulativeHits_E*(CumulativeHits_iy+0.5)*2.2)/Sum$(CumulativeHits_E),2)))/Sum$(CumulativeHits_E))")


tree->Draw("CumulativeHits_iy:CumulativeHits_ix", "CumulativeHits_E * (rms > 2 && nChargedMerged <= 1 && sqrt(pow(Photons_x[0]-Photons_x[1], 2) + pow(Photons_y[0]-Photons_y[1], 2)) > 5) * (Entry$ == 523)", "zcol")


# pi0_h4_attempts
