function T = parse_swarm_sp3(filename,satellite)
% PARSE_SWARM_SP3 Parse SP3 P/V records for one satellite.
% SP3 positions are km; SP3 velocity fields are decimeters/second.
    if nargin < 2, satellite = 'L47'; end
    lines = readlines(filename);
    epochs = datetime.empty(0,1);
    positions = zeros(0,3);
    velocities = zeros(0,3);
    currentEpoch = NaT;
    currentPosition = [];
    for k = 1:numel(lines)
        line = char(lines(k));
        if startsWith(line,'*')
            values = sscanf(line(2:end),'%f');
            currentEpoch = datetime(values(1),values(2),values(3),...
                values(4),values(5),values(6));
            currentPosition = [];
        elseif startsWith(line,['P' satellite])
            currentPosition = [str2double(line(5:18)),...
                               str2double(line(19:32)),...
                               str2double(line(33:46))];
        elseif startsWith(line,['V' satellite]) && ~isempty(currentPosition)
            velocity = [str2double(line(5:18)),...
                        str2double(line(19:32)),...
                        str2double(line(33:46))]/10000;
            if all(isfinite(currentPosition)) && all(isfinite(velocity)) && ...
                    norm(currentPosition)>6378 && norm(currentPosition)<100000 && norm(velocity)<20
                epochs(end+1,1) = currentEpoch; %#ok<AGROW>
                positions(end+1,:) = currentPosition; %#ok<AGROW>
                velocities(end+1,:) = velocity; %#ok<AGROW>
            end
        end
    end
    T = table(epochs,positions(:,1),positions(:,2),positions(:,3),...
        velocities(:,1),velocities(:,2),velocities(:,3),...
        'VariableNames',{'GPSTime','x_itrf_km','y_itrf_km','z_itrf_km',...
        'vx_itrf_km_s','vy_itrf_km_s','vz_itrf_km_s'});
end
