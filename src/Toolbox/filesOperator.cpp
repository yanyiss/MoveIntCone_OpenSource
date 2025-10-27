#include "filesOperator.h"
void getFiles(std::string path, std::vector<std::string>& files)
{
	//文件句柄
	intptr_t  hFile = 0;
	//文件信息
	struct _finddata_t fileinfo;
	std::string p;
	if ((hFile = _findfirst(p.assign(path).append("\\*").c_str(), &fileinfo)) != -1)
	{
		do
		{
			//如果是目录,迭代之
			//如果不是,加入列表
			if ((fileinfo.attrib & _A_SUBDIR))
			{
				if (strcmp(fileinfo.name, ".") != 0 && strcmp(fileinfo.name, "..") != 0)
					getFiles(p.assign(path).append("\\").append(fileinfo.name), files);
			}
			else
			{
				files.push_back(p.assign(path).append("\\").append(fileinfo.name));
			}
		} while (_findnext(hFile, &fileinfo) == 0);
		_findclose(hFile);
	}
}



bool createDirectoryIfMissing(const std::string& dirName) {
	try {
		fs::path dirPath(dirName);

		// 检查是否存在且是目录
		if (!fs::exists(dirPath)) {
			std::cout << "目录不存在，正在创建: " << dirName << std::endl;
			return fs::create_directories(dirPath);  // 创建目录（包含父目录）
		}

		if (!fs::is_directory(dirPath)) {
			std::cerr << "同名文件存在，但非目录: " << dirName << std::endl;
			return false;
		}

		std::cout << "目录已存在: " << dirName << std::endl;
		return true;
	}
	catch (const fs::filesystem_error& e) {
		std::cerr << "操作失败: " << e.what() << std::endl;
		return false;
	}
}
