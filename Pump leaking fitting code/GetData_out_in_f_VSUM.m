function [Vout,Vin,f,V_SUM] = GetData_out_in_f_VSUM(fileName)
 fname = sprintf('%s.txt',fileName);
 file_exp = fopen(fname,'r');
 Data = fscanf(file_exp,'%f %f %f %f', [4,100]);
 Vin = Data(1,:)';
 Vout = Data(2,:)';
 f = Data(3,:)';
 V_SUM = Data(4,:)';
 fclose(file_exp);
  
