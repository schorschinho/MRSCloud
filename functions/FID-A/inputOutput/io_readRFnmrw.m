%io_readRFnmrw.m
% OUTPUTS:
% rf         = Input rf pulse waveform saved as a matlab array with 3
%               columns (phase, magnitude, duration).
% info       = Empty. Not required.  

function [rf,info]=io_readRFtxt(filename)

% For these basic text files, the data can be read simply using the load
% function:

RF=load(filename);
   
rf(:,1)=RF(:,3); %phase in deg
rf(:,2)=RF(:,1); %amp in a.u.
% if size(RF,2)<3
    rf(:,3)=ones(length(RF(:,1)),1);
% else
%     rf(:,3)=RF(:,4);
% end
info.grad=RF(:,4);

% info=[];


   