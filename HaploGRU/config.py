from dataclasses import dataclass

@dataclass
class Config:
    # 数据相关
    data_path = {
        'sequence_lineage': '/p300s/apod/lihy/dy_data/Static_division/2024_12/sequence_lineage.csv',
        'mutations': '/p300s/apod/lihy/dy_data/Mutation.txt'
    }
    random_state = 42
    
    # SNP编码相关
    max_snps = 128
    genome_length = 30000  # 用于位置归一化
    
    # 模型架构
    model_params = {
        'num_features': 4,  # [位置, 类型, 删除长度/原核苷酸, 变异后首字符]
        'hidden_size': 128,  # RNN隐藏层大小
        'num_layers': 2,     # RNN层数
        'bidirectional': True,  # 是否使用双向RNN
        'fc1_out': 256,
        'dropout': 0.1
    }
    
    # 训练相关
    train_params = {
        'batch_size': 2048,
        'num_epochs': 150,
        'learning_rate': 0.001
    }
    
    # wandb配置
    wandb_config = {
        'project': 'lineage_classifier',
        'mode': 'offline',
        'version': 1,
    }
    
    # 数据处理相关
    data_params = {
        'num_workers': None,  # None表示使用所有可用CPU核心
        'pin_memory': True,   # 使用固定内存
        'prefetch_factor': 2  # 预加载的batch数量
    } 
    
    # 模型保存和加载相关
    model_config = {
        'load_model': False,
        'model_path': None,
        'continue_training': True,
        'use_loaded_config': False  # 使用当前文件中的新配置
    }
    
    # 新增评估配置
    eval_params = {
        'full_eval_interval': 5,  # 每5个epoch执行完整评估
        'enable_top_k': True,
        'enable_attention': True,
        'enable_confusion_matrix': True
    }
    
    @property
    def name(self):
        """根据参数组合生成实验名称"""
        params = []
        # 添加基础模型类型
        params.append("GRU")
        
        # 添加训练参数
        params.append(f"batch_{self.train_params['batch_size']}")
        params.append(f"lr_{self.train_params['learning_rate']:.0e}")
        
        # 添加模型参数
        params.append(f"layers_{self.model_params['num_layers']}")
        params.append(f"hid_{self.model_params['hidden_size']}")
        params.append(f"drop_{self.model_params['dropout']}")
        
        # 添加序列长度
        params.append(f"maxlen_{self.max_snps}")
        
        # 用下划线连接所有参数
        return "-".join(params) 

