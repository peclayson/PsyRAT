function hex = psyrat_canonical_digest(value)
%PSYRAT_CANONICAL_DIGEST SHA-256 of a canonical, exact serialization of a MATLAB value.
%   HEX = PSYRAT_CANONICAL_DIGEST(VALUE) returns the lowercase hexadecimal
%   SHA-256 of the byte stream defined below. Two values give the same
%   digest exactly when they are equal in the sense stated under WHY THESE
%   CHOICES; a value of a class not listed is refused with the error
%   'psyrat_canonical_digest:unsupportedClass', so an unforeseen class is
%   never hashed lossily.
%
%   ONE IMPLEMENTATION. This is the serialization of the renewal battery of
%   the Gamma analyses 15/16 (tests/helpers/PsyRATRenewalBattery.digest calls
%   this function) and of the record of the non-draw inputs of the Gamma
%   15/16 gate (psyrat_gamma_difftrt_certificate, 'gate_inputs'), whose
%   digest decides whether a gate verdict stored at fit time may be reused.
%
%   THE STREAM. Written depth first; every value starts with an ASCII header
%   that names its class and its size, so that two different values cannot
%   give the same stream:
%     <class>:<ndims>:<d1>x<d2>x...;   then the payload
%     double, single    the IEEE 754 bit patterns, little endian, in MATLAB's
%                       column-major order. Every NaN is written as the
%                       single pattern 7FF8000000000000 (single: 7FC00000)
%                       and -0 as +0. A complex array writes its real then
%                       its imaginary parts; a sparse array is made full
%                       first (class tag '<class>_sparse').
%     intN, uintN       the integers, little endian
%     logical           one byte per element (0 or 1); a sparse logical is
%                       made full first and tagged 'logical_sparse'
%     char              the UTF-16 code units, little endian
%     string            each element as 'missing;' or as its char value
%     cell              each element in column-major order
%     struct            the number of fields and the field names SORTED
%                       (character codes), each as a char value; then,
%                       element by element (column-major), the value of each
%                       field in that sorted order
%     table             'table:<rows>x<vars>;' then the variable names (in
%                       their order), the row names, the dimension names,
%                       the description, the variable descriptions, the
%                       variable units, the UserData, and each variable's
%                       value in variable order. A table with custom
%                       properties or with variable continuity set is
%                       refused (not serialized here).
%     function_handle   REFUSED: func2str omits the values an anonymous
%                       function captured, so two different handles could
%                       give one digest.
%     categorical       'ordinal;' or 'nominal;', the categories (a cellstr
%                       value, in their order), then the category codes as
%                       a double array (NaN for <undefined>). Participant
%                       identifiers keep the class of the user's input
%                       (psyrat_computevarcomp, local_dynrel_ssinfo), which
%                       can be categorical.
%
%   WHY THESE CHOICES. Bit patterns, not decimal text: decimal formatting
%   rounds and its rules differ by platform; the bit pattern is exact. NaN
%   and -0 are canonicalized because equality is read as MATLAB's value
%   equality (isequaln treats every NaN as equal, isequal treats -0 as 0);
%   a NaN payload or a sign of zero is not a reported value, and processors
%   may produce different NaN payloads for the same operation. Class and
%   size are part of the stream because a change of class or shape is a
%   change of value (stricter than isequal, which equates double 1 and
%   logical true). Field order is sorted because a struct's field order
%   carries no value (isequal ignores it).
%
%   EXACT ON ONE PLATFORM FAMILY. The serialization itself is
%   platform-independent (little endian is enforced); the VALUES it is given
%   may differ in the last bit between processors or MATLAB versions when
%   they are computed results.
%
%   Base MATLAB with the Java runtime MATLAB ships
%   (java.security.MessageDigest, as psyrat_hash_file). No random number is
%   drawn, nothing is kept between calls, and no file is written.

% Copyright (C) 2026 Peter E. Clayson
% SPDX-License-Identifier: GPL-3.0-or-later

md = java.security.MessageDigest.getInstance('SHA-256');
local_feed(md,value);
hex = lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end

function local_feed(md,v)
%Write one value to the digest, depth first.
sz = size(v);
dims = strjoin(arrayfun(@(d) sprintf('%d',d),sz,'UniformOutput',false),'x');
head = @(cls) uint8(sprintf('%s:%d:%s;',cls,numel(sz),dims));
if istable(v)
    md.update(uint8(sprintf('table:%dx%d;',height(v),width(v))));
    local_feed(md,v.Properties.VariableNames);
    local_feed(md,v.Properties.RowNames);
    pr = v.Properties;
    if ~isempty(fieldnames(pr.CustomProperties)) || ~isempty(pr.VariableContinuity)
        error('psyrat_canonical_digest:unsupportedClass', ...
            'The canonical serialization does not handle custom table properties or continuity.');
    end
    local_feed(md,pr.DimensionNames);
    local_feed(md,pr.Description);
    local_feed(md,pr.VariableDescriptions);
    local_feed(md,pr.VariableUnits);
    local_feed(md,pr.UserData);
    names = v.Properties.VariableNames;
    for k = 1:numel(names)
        local_feed(md,v.(names{k}));
    end
elseif isstruct(v)
    names = sort(fieldnames(v));
    md.update(head('struct'));
    md.update(uint8(sprintf('%d;',numel(names))));
    for k = 1:numel(names)
        local_feed(md,names{k});
    end
    for e = 1:numel(v)
        for k = 1:numel(names)
            local_feed(md,v(e).(names{k}));
        end
    end
elseif iscell(v)
    md.update(head('cell'));
    for e = 1:numel(v)
        local_feed(md,v{e});
    end
elseif ischar(v)
    md.update(head('char'));
    if ~isempty(v)
        md.update(local_little_endian(typecast(uint16(v(:)'),'uint8'),2));
    end
elseif isstring(v)
    md.update(head('string'));
    for e = 1:numel(v)
        if ismissing(v(e))
            md.update(uint8('missing;'));
        else
            local_feed(md,char(v(e)));
        end
    end
elseif islogical(v)
    if issparse(v)
        md.update(head('logical_sparse'));
    else
        md.update(head('logical'));
    end
    if ~isempty(v)
        md.update(uint8(full(v(:)')));
    end
elseif isa(v,'double') || isa(v,'single')
    cls = class(v);
    if issparse(v)
        v = full(v);
        cls = [cls '_sparse'];
    end
    if ~isreal(v)
        md.update(head(['complex_' cls]));
        local_feed_float(md,real(v));
        local_feed_float(md,imag(v));
    else
        md.update(head(cls));
        local_feed_float(md,v);
    end
elseif isinteger(v)
    md.update(head(class(v)));
    if ~isempty(v)
        bytes = typecast(v(:)','uint8');
        md.update(local_little_endian(bytes,numel(bytes)/numel(v)));
    end
elseif iscategorical(v)
    md.update(head('categorical'));
    if isordinal(v)
        md.update(uint8('ordinal;'));
    else
        md.update(uint8('nominal;'));
    end
    local_feed(md,reshape(categories(v),1,[]));
    codes = double(v);
    codes(isundefined(v)) = NaN;
    local_feed(md,codes);
else
    error('psyrat_canonical_digest:unsupportedClass', ...
        'The canonical serialization does not handle class %s.',class(v));
end
end

function local_feed_float(md,x)
%IEEE 754 bits, NaN and -0 canonicalized (header).
if isempty(x)
    return
end
x = x(:)';
if isa(x,'double')
    b = typecast(x,'uint64');
    b(isnan(x)) = typecast(uint8([0 0 0 0 0 0 248 127]),'uint64');
    b(x == 0) = uint64(0);
    md.update(local_little_endian(typecast(b,'uint8'),8));
else
    b = typecast(x,'uint32');
    b(isnan(x)) = typecast(uint8([0 0 192 127]),'uint32');
    b(x == 0) = uint32(0);
    md.update(local_little_endian(typecast(b,'uint8'),4));
end
end

function bytes = local_little_endian(bytes,width)
%Little-endian order. typecast uses the processor's order, which is little
%endian on every platform MATLAB supports today; on a big-endian machine the
%bytes of each element are reversed.
[~,~,endian] = computer;
if endian == 'B' && width > 1
    bytes = reshape(flipud(reshape(bytes,width,[])),1,[]);
end
end
