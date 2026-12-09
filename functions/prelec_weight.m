function w = prelec_weight(p, alpha)
% Prelec (1998) probability weighting, w(p) = exp(-(-ln p)^alpha), for one participant.
% p: probabilities in (0, 1]; alpha: that participant's fitted weighting parameter.
w = exp(-(-log(p)) .^ alpha);
end
