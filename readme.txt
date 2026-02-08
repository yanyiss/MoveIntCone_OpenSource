change the "global_dir" in config.json to your path
copy the *.dlls to the folder which contains MoveIntCones.exe

mkdir build
cd build
cmake ..
make
MoveIntCones.exe config.json

Note: Since we do not have a robust implementation for detecting handles and tunnels, the code for high-genus cases is not reliable. Therefore, we only provide the code for genus-zero meshes. If you have a practical need for the high-genus version, please contact **[duweiyou@mail.ustc.edu.cn](mailto:duweiyou@mail.ustc.edu.cn)** or **[3479957036@qq.com](mailto:3479957036@qq.com)**.
That said, as I will soon be starting full-time work, I may not be able to respond promptly.
