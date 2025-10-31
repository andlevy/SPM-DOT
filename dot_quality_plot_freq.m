function dot_quality_plot_freq(ax,modality,t,y,units,chnum,legs,bad,events)


switch modality
    case 'nirs'
        dot_quality_plot_freq_nirs(ax,modality,t,y,units,chnum,legs,bad,events)
    case 'phys'
        dot_quality_plot_freq_phys(ax,modality,t,y,units,chnum,legs,bad,events)
end
