这是`rswfn-api`的python包装，本质上是用python给我写的rust库套个壳，技术上使用 pyo3+maturin 架构

src_rs是先用pyo3写的python库，会生成一个_core.pyd文件，但是由于没有类型及代码提示因此需要再加一层python封装

src_py/python是最终的python代码，内部的所有逻辑都通过pywfn._core实现，函数的参数以及返回值都有应该有类型标注

src_rs不是直接使用的，因此代码不需要有注释；src_py/python是最终需要用到的，因此要有注释，注释来源参考`rswfn-api`

src_rs以及src_py/python内的结构应该与`rswfn-api`的结构保持一致

tests是测试代码，每次修改后要保证所有测试通过，参考rswfn(E:\code\rswfn)项目的测试代码

python库通过maturin构建，`maturin develop`是开发版，测试时使用这个，测试通过之后使用`maturin build --release`生成发布版

对齐时，确保rswfn-api是最新版本，pywfn的目录层级要与其保持一致，内部包含的函数也要一致，对齐时不需要查看rswfn-cli的代码，只需要查看文档接口就行，只需要知道有哪些模块，有哪些结构体和函数以及函数接口就可以了

发布时，更新一下版本号，发布到`pypi`以及`github release`中

凡是`rswfn-api`能做的事，pywfn也要能做
