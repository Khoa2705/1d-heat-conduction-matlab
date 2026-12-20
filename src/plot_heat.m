function plot_heat(x_full, t_full, u_hist)
% 2D Heatmap for Crank-Nicolson 
figure;
imagesc(x_full, t_full, u_hist);
axis xy;
colormap("turbo");
colorbar;
xlabel("Position (m)"); ylabel("Time (s)"); title("2D Heatmap Crank-Nicolson");
exportgraphics(gcf, 'figures/2Dheatmap_cn.png', Resolution=300);

% 3D Heatmap for Crank-Nicolson
[x_grid, y_grid] = meshgrid(x_full, t_full); % Meshgrid change the position of row and column => output = column x row
figure;
surf(x_grid, y_grid, u_hist);
view(-45, 30);
shading interp;
colormap("parula");
colorbar;
xlabel("Position (m)"); ylabel("Time (s)"); zlabel("Temperature (°C)"); title("3D Heatmap Crank-Nicolson")
exportgraphics(gcf, 'figures/3Dheatmap_cn.png', Resolution=300);

end