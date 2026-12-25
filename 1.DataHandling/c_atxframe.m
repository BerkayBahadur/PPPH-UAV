function c_atxframe(fclk,fatx)
% C_ATXFRAME  Warn if the antenna file does not match the one used by the
% orbit/clock product. Satellite PCO/PCV must be those of the product
% (e.g. IGS14 products with igs14.atx, IGS20 products with igs20.atx);
% otherwise the float ambiguities absorb elevation-dependent errors and
% ambiguity resolution fails.

pc = '';
fid = fopen(fclk,'r');
if fid<0, return, end
for i=1:400
    t = fgetl(fid);
    if ~ischar(t) || contains(t,'END OF HEADER'), break, end
    if contains(t,'SYS / PCVS APPLIED') || contains(t,'# OF SOLN STA / TRF')
        m = regexpi(t,'IGS\d\d','match','once');
        if ~isempty(m), pc = upper(m); break, end
    end
end
fclose(fid);

pa = '';
fid = fopen(fatx,'r');
if fid<0, return, end
for i=1:2000
    t = fgetl(fid);
    if ~ischar(t), break, end
    if contains(t,'SINEX CODE') || contains(t,'END OF HEADER')
        m = regexpi(t,'IGS\d\d','match','once');
        if ~isempty(m), pa = upper(m); break, end
    end
end
fclose(fid);
if isempty(pa)
    [~,nm] = fileparts(fatx);
    m = regexpi(nm,'igs\d\d','match','once');
    if ~isempty(m), pa = upper(m); end
end

if ~isempty(pc) && ~isempty(pa) && ~strcmp(pc,pa)
    warning(['The clock product refers to %s but the antenna file is %s: ' ...
        'use the %s ANTEX file of the product for consistent satellite PCO/PCV.'], pc, pa, lower(pc));
end
end
